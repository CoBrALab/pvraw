import warnings
from functools import partial

import numpy as np

from pvraw.lib.utils import get_value


def is_all_element_same(listobj):
    if listobj is None:
        return True
    else:
        return all(map(partial(lambda x, y: x == y, y=listobj[0]), listobj))


def _positive_int(value) -> int | None:
    if value is None:
        return None
    try:
        n = int(np.atleast_1d(value).reshape(-1)[0])
    except (TypeError, ValueError, IndexError):
        return None
    return n if n > 0 else None


def dataset_scale(dataset):
    """Intensity slope and offset of `dataset`, defaulting to ``(1.0, 0.0)``.

    TEMPORARY ADR 0002 compatibility fallback for `brukerapi==0.5.0`:
    `d3proc`-only legacy reconstructions (no ``reco`` or ``visu_pars``) do not
    populate ``slope``/``offset`` in `brukerapi` 0.5.0. Fixed upstream in
    https://github.com/isi-nmr/brukerapi-python/pull/237; delete once that
    release becomes the minimum ``brukerapi`` floor in ``pyproject.toml``
    (see ADR 0002 Addendum).
    """
    slope = getattr(dataset, 'slope', None)
    offset = getattr(dataset, 'offset', None)
    return (1.0 if slope is None else slope, 0.0 if offset is None else offset)


def legacy_frame_layout(dataset) -> list[tuple[str, int]] | None:
    """TEMPORARY ADR 0002 fallback: factor `brukerapi` 0.5.0's collapsed
    trailing ``'frame'`` axis on legacy PV2/3 data without ``visu_pars``.

    Upstream issue/PR: https://github.com/isi-nmr/brukerapi-python/pull/237
    (``Dataset._legacy_frame_layout``). When a legacy dataset lacks
    ``visu_pars``, `brukerapi==0.5.0` collapses all non-block frames into a
    single trailing ``'frame'`` axis. Factor that axis using
    ``acqp``/``imnd``/``reco`` metadata in Fortran (fastest-to-slowest) order
    matching ``brukerapi#237`` and FILE_FORMAT.md §§5.2, 6.11, 7.4, 8:
    innermost ``echo``, ``slice``, ``movie``; outermost ``cycle``, ``complex``.
    Unexplained or inconsistent frame counts stay flat (``'frame'``) rather
    than guessing whether an unknown loop sits inside or outside ``slice``.

    Returns None when ``visu_pars`` is present or when `brukerapi` has already
    expanded the frame axes (including future upstream releases carrying #237).

    Removal condition: delete this function and its call sites once a
    ``brukerapi`` release carrying isi-nmr/brukerapi-python#237 is published
    and the minimum ``brukerapi`` floor in ``pyproject.toml`` is raised to it
    (see ``docs/adr/0002-delegate-bruker-reading-to-brukerapi.md`` Addendum).
    """
    params = getattr(dataset, 'parameters', None) or {}
    if params.get('visu_pars') is not None:
        return None
    raw_types = [str(name).lower() for name in getattr(dataset, 'dim_type', ())]
    shape = tuple(getattr(dataset, 'shape_final', ()) or ())
    if not raw_types or raw_types[-1] != 'frame' or len(shape) < len(raw_types):
        return None
    n_frames = int(shape[len(raw_types) - 1])
    if n_frames <= 1:
        return None

    acqp = params.get('acqp')
    imnd = params.get('imnd')
    reco = params.get('reco')
    encoded_dim = getattr(dataset, 'encoded_dim', len(raw_types) - 1)

    img_type = get_value(reco, 'RECO_image_type')
    is_complex = img_type is not None and 'COMPLEX' in str(img_type).upper()
    nr = _positive_int(get_value(acqp, 'NR'))
    ni = _positive_int(get_value(acqp, 'NI'))
    n_echo = (_positive_int(get_value(acqp, 'ACQ_n_echo_images'))
              or _positive_int(get_value(imnd, 'IMND_n_echo_images')))
    n_movie = _positive_int(get_value(acqp, 'ACQ_n_movie_frames'))
    nslices = (_positive_int(get_value(acqp, 'NSLICES'))
               or _positive_int(get_value(imnd, 'IMND_n_slices')))

    # Do not guess axis semantics when a minimal legacy dataset (e.g.
    # d3proc-only or NI/NR without NSLICES/echo/movie/complex) omits all
    # semantic frame descriptors.
    has_semantic = any((
        is_complex,
        bool(n_echo and n_echo > 1),
        bool(n_movie and n_movie > 1),
        encoded_dim == 2 and nslices is not None,
        encoded_dim != 2 and bool(nr and nr > 1),
    ))
    if not has_semantic:
        return [('frame', n_frames)]

    rem = n_frames
    outer: list[tuple[str, int]] = []
    inner: list[tuple[str, int]] = []

    if is_complex and rem % 2 == 0:
        outer.append(('complex', 2))
        rem //= 2

    ni_base = (nslices if (encoded_dim == 2 and nslices) else 1) * (
        n_echo if (n_echo and n_echo > 1) else 1
    )
    movie_in_ni = bool(
        n_movie and n_movie > 1 and ni is not None and ni % (ni_base * n_movie) == 0
    )
    movie_done = False

    if nr and nr > 1 and rem % nr == 0:
        if not movie_in_ni and n_movie and n_movie > 1 and nr % n_movie == 0:
            cycles = nr // n_movie
            if cycles > 1:
                outer.append(('cycle', cycles))
            outer.append(('movie', n_movie))
            movie_done = True
        else:
            outer.append(('cycle', nr))
        rem //= nr

    if n_echo and n_echo > 1 and rem % n_echo == 0:
        inner.append(('echo', n_echo))
        rem //= n_echo

    if encoded_dim == 2 and nslices and nslices > 1 and rem % nslices == 0:
        inner.append(('slice', nslices))
        rem //= nslices

    if not movie_done and n_movie and n_movie > 1 and rem % n_movie == 0:
        inner.append(('movie', n_movie))
        rem //= n_movie

    if rem > 1 or (
        encoded_dim == 2
        and nslices
        and nslices > 1
        and not any(name == 'slice' for name, _ in inner)
    ):
        # Unexplained or inconsistent frame count (e.g. cardiac cine or
        # method-specific loops absent from ACQP). Do not guess whether an
        # unknown factor sits inner or outer to slice, or slices will mix.
        return [('frame', n_frames)]

    axes = inner + list(reversed(outer))
    return axes or [('frame', n_frames)]


def _expanded_shape(dataset, labels):
    shape = tuple(dataset.shape_final)
    legacy_axes = legacy_frame_layout(dataset)
    if legacy_axes is not None:
        raw_len = len(dataset.dim_type)
        shape = shape[:raw_len - 1] + tuple(size for _, size in legacy_axes)
    return shape[:len(labels)]


def axis_labels(dataset):
    """One lower-case name per axis of the reconstruction's image array.

    `brukerapi` names every axis: the encoded spatial axes from
    ``VisuCoreDimDesc``, then one per Frame Group (``FG_ECHO`` and so on).
    Strip the ``FG_`` prefix so the rest of the code reads ``echo``, ``slice``,
    ``diffusion``.

    Two axes need naming rather than renaming. A reconstruction with no frame
    groups carries a trailing size-1 ``frame`` placeholder, which is dropped --
    a 3D volume is ``(x, y, z)``, not ``(x, y, z, 1)``. A trailing ``frame``
    axis of length > 1 (legacy PV2/3 multi-frame 2D data in `brukerapi` 0.5.0)
    is factored into its logical axes (or kept if unfactorable) rather than
    dropped. A single-slice 2D acquisition carries an inserted size-1 third
    axis, which *is* the slice axis the affine's third column addresses, so it
    is named as one.
    """
    labels = []
    for name in dataset.dim_type:
        name = str(name)
        labels.append(name[3:].lower() if name.upper().startswith('FG_') else name.lower())
    shape = tuple(getattr(dataset, 'shape_final', ()) or ())
    if labels[-1:] == ['frame']:
        legacy_axes = legacy_frame_layout(dataset)
        if legacy_axes is not None:
            labels = labels[:-1] + [name for name, _ in legacy_axes]
        elif len(shape) < len(labels) or shape[len(labels) - 1] == 1:
            labels = labels[:-1]
    if dataset.get('is_single_slice', False) and len(labels) > 2:
        labels[2] = 'slice'
    return labels


def frame_groups(dataset):
    """``(name, size)`` for each Frame Group axis of the reconstruction.

    The spatial axes -- including the size-1 slice axis inserted for a
    single-slice acquisition, which is not a frame group -- are excluded, so
    this is the ParaVision Frame Group list with its sizes.
    """
    labels = axis_labels(dataset)
    sizes = _expanded_shape(dataset, labels)
    first = dataset.encoded_dim + (1 if dataset.get('is_single_slice', False) else 0)
    return list(zip(labels[first:], sizes[first:]))


def normalized_axes(labels, shape):
    """Axis names and sizes with the slice axis at position k (2).

    The affine's third column addresses k, so the slice axis has to be there
    and has to exist: a single-slice 2D acquisition stores no slice axis at
    all, and a 2D acquisition whose extra axes are frame groups would otherwise
    have those frames mistaken for slices. Returns new lists, leaving the
    inputs alone; ``BaseMethods._normalize_slice_axis`` moves the array to
    match.
    """
    labels, shape = list(labels), list(shape)
    # For a 3D multi-package volume (e.g. PV360 OrthoReformating), axes 0..2 are
    # already spatial (x, y, z) and the trailing 'slice' axis indexes packages;
    # swapping it into axis 2 would corrupt the 3D volume into (x, y, n_packs, z).
    if 'slice' in labels and labels[:3] != ['spatial', 'spatial', 'spatial']:
        axis = labels.index('slice')
        if axis != 2:
            labels[axis], labels[2] = labels[2], labels[axis]
            shape[axis], shape[2] = shape[2], shape[axis]
    elif labels[:2] == ['spatial', 'spatial'] and labels[2:3] != ['spatial']:
        labels.insert(2, 'slice')
        shape.insert(2, 1)
    return labels, shape


def image_shape(dataset):
    """The shape one reconstruction assembles to, without reading its data."""
    labels = axis_labels(dataset)
    return normalized_axes(labels, _expanded_shape(dataset, labels))[1]


def collapse_scale(factors):
    """One value when every frame shares it, else the per-frame array.

    NIfTI's ``scl_slope``/``scl_inter`` are scalars, so a uniform factor lets
    the image stay in its stored word type instead of widening to float.
    """
    values = np.atleast_1d(factors)
    return values[0].item() if is_all_element_same(values.tolist()) else values


class BaseHelper:
    def __init__(self):
        self.warns = []

    def _warn(self, message):
        warnings.warn(message, UserWarning)
        self.warns.append(message)

    def get(self, attr):
        return getattr(self, attr) if hasattr(self, attr) else None
