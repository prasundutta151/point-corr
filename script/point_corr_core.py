"""Angular pair counting, positional Monte Carlo, and spatial jackknife support."""
import csv
import hashlib
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

METHODS = ['natural', 'davis-peebles', 'hewett', 'hamilton', 'landy-szalay']
_RANDOM_CACHE = {}


def xyz(pos):
    ra, dec = np.deg2rad(pos).T
    return np.column_stack((np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)))


def angular_limits(data):
    """Exact positive nearest/farthest separations, without an N-by-N matrix."""
    vectors = np.unique(xyz(data), axis=0)
    if len(vectors) < 2:
        raise ValueError('At least two distinct positions are needed for automatic angular limits')
    tree = cKDTree(vectors)
    nearest = tree.query(vectors, k=2)[0][:, 1].min()
    # The nearest point to an antipode is the farthest from the original point.
    far_indices = tree.query(-vectors, k=1)[1]
    farthest = np.linalg.norm(vectors-vectors[far_indices], axis=1).max()
    return tuple(np.rad2deg(2*np.arcsin(np.clip(c/2, 0, 1)))
                 for c in (nearest, farthest))


def angular_bins(low, high, nbin, kind, data=None):
    if not 0 <= low < high <= 180:
        raise ValueError('Require 0 <= th_min < th_max <= 180 degrees')
    if kind == 'equal-count':
        if data is None:
            raise ValueError('Equal-count bins require data positions')
        # Unique unordered DD separations. Work in-place to limit temporary
        # storage; this mode needs O(N_data**2) bin-construction memory.
        separations = pdist(xyz(data))
        separations /= 2
        np.clip(separations, 0, 1, out=separations)
        np.arcsin(separations, out=separations)
        separations *= 360/np.pi
        tolerance = 1e-12
        separations = separations[(separations >= low-tolerance) &
                                  (separations <= high+tolerance)]
        if len(separations) < nbin:
            raise ValueError('Too few data pairs in the angular range; reduce --nbin or widen limits')
        theta = np.quantile(separations, np.linspace(0, 1, nbin+1), overwrite_input=True)
        theta[0], theta[-1] = low, high
        if np.any(np.diff(theta) <= 0):
            raise ValueError('Tied pair separations prevent distinct equal-count edges; reduce --nbin')
        centers = (theta[:-1]+theta[1:])/2
    elif kind == 'log':
        if low == 0:
            raise ValueError('Logarithmic bins require th_min > 0')
        theta = np.geomspace(low, high, nbin+1)
        centers = np.sqrt(theta[:-1]*theta[1:])
    else:
        t = np.linspace(0, 1, nbin+1)
        # One e-fold across the full range; exp is distinct from log edges.
        fraction = np.expm1(t)/np.expm1(1.) if kind == 'exp' else t
        theta = low+(high-low)*fraction
        theta[0], theta[-1] = low, high
        centers = (theta[:-1]+theta[1:])/2
    return theta, centers


def counts(a, b, edges, auto=False):
    # count_neighbors includes self-pairs and both directions for auto counts.
    histogram = a.count_neighbors(b, edges, cumulative=False)
    return histogram[1:].astype(float) / (2 if auto else 1)


def correlations(d, r, edges, methods):
    if len(d) < 2 or len(r) < 2:
        return np.full((len(methods), len(edges)-1), np.nan)
    # Reference geometry is fixed across positional realizations. Cache its
    # tree and RR per worker, including each jackknife reference subset.
    key = (hashlib.blake2b(r.tobytes(), digest_size=16).digest(), edges.tobytes())
    if key not in _RANDOM_CACHE:
        rt = cKDTree(xyz(r))
        rr = counts(rt, rt, edges, True) / (len(r)*(len(r)-1)/2)
        if len(_RANDOM_CACHE) >= 32:
            _RANDOM_CACHE.clear()
        _RANDOM_CACHE[key] = rt, rr
    rt, rr = _RANDOM_CACHE[key]
    dt = cKDTree(xyz(d))
    dd = counts(dt, dt, edges, True) / (len(d)*(len(d)-1)/2)
    dr = counts(dt, rt, edges) / (len(d)*len(r))
    with np.errstate(divide='ignore', invalid='ignore'):
        values = {'natural': dd/rr-1, 'davis-peebles': dd/dr-1,
                  'hewett': (dd-dr)/rr, 'hamilton': dd*rr/dr**2-1,
                  'landy-szalay': (dd-2*dr+rr)/rr}
    result = np.array([values[m] for m in methods])
    result[~np.isfinite(result)] = np.nan
    return result


def random_control(random, ndata, edges, seed):
    """One Landy–Szalay null measurement from disjoint random subsets.

    Split rather than correlate a catalogue against itself, which would couple
    DD and DR and bias the control. No positional perturbations are applied.
    """
    indices = np.random.default_rng(seed).permutation(len(random))
    split = min(ndata, len(random)//2)
    if split < 2 or len(random)-split < 2:
        raise ValueError('At least four random positions are required for the random control')
    return correlations(random[indices[:split]], random[indices[split:]],
                        edges, ['landy-szalay'])[0]


def ic_template(random, theta, slope):
    """RR-weighted power-law template over the FULL reference footprint.

    Positive distinct random-pair separations define integration support.
    Fine logarithmic integration plus subdivisions of every measurement bin
    avoid using bin centres for wide equal-count bins.
    """
    low, high = angular_limits(random)
    mesh = np.unique(np.r_[np.geomspace(low, high, 513), theta,
                           *[np.linspace(a, b, 33) for a, b in zip(theta[:-1], theta[1:])]])
    chord = 2*np.sin(np.deg2rad(mesh)/2)
    chord[0] = np.nextafter(chord[0], -np.inf)
    chord[-1] = np.nextafter(chord[-1], np.inf)
    tree = cKDTree(xyz(random))
    rr = counts(tree, tree, chord, True)
    shape = np.sqrt(np.maximum(mesh[:-1], low)*np.maximum(mesh[1:], low))**(-slope)
    if rr.sum() <= 0:
        raise ValueError('No random pairs available for integral-constraint integration')
    constant = np.sum(rr*shape)/rr.sum()
    template = []
    for a,b in zip(theta[:-1], theta[1:]):
        mask = (mesh[:-1] >= a) & (mesh[1:] <= b)
        weight = rr[mask].sum()
        template.append(np.sum(rr[mask]*shape[mask])/weight if weight else np.nan)
    return np.array(template), constant


def fit_integral_constraint(mean, sigma, template, constant):
    """Linear weighted fit w_obs=A*(RR-averaged power law - C).

    Return A and h such that the fitted additive correction is h @ w_obs.
    Uses diagonal errors; does not include model/slope/mask uncertainty.
    """
    model = template-constant
    valid = np.isfinite(mean) & np.isfinite(sigma) & (sigma > 0) & np.isfinite(model)
    if valid.sum() < 3:
        raise ValueError('Finite correction needs at least three bins with positive finite uncertainties')
    denominator = np.sum((model[valid]/sigma[valid])**2)
    if denominator <= 0:
        raise ValueError('Integral-constraint amplitude is unconstrained')
    coefficients = np.zeros_like(mean)
    coefficients[valid] = model[valid]/sigma[valid]**2/denominator
    amplitude = np.sum(coefficients[valid]*mean[valid])
    if amplitude <= 0:
        raise ValueError('Power-law finite correction fit has nonpositive amplitude; use a different model/range')
    return amplitude, constant*coefficients


def regions(pos, bounds, side):
    lo, hi, slo, shi = bounds
    ix = np.clip(((pos[:, 0]-lo)/(hi-lo)*side).astype(int), 0, side-1)
    iy = np.clip(((np.sin(np.deg2rad(pos[:, 1]))-slo)/(shi-slo)*side).astype(int), 0, side-1)
    return iy*side+ix


def realization(job):
    data, errors, random, edges, methods, bounds, side, seed = job
    rng = np.random.default_rng(seed)
    d = data + rng.normal(size=data.shape)*errors
    # Reflect across the poles, keeping equivalent spherical coordinates.
    dec = (d[:, 1]+180) % 360-180
    over, under = dec > 90, dec < -90
    d[over | under, 0] += 180
    dec[over] = 180-dec[over]
    dec[under] = -180-dec[under]
    d[:, 1] = dec
    center = correlations(d, random, edges, methods)
    labels_d, labels_r = regions(d, bounds, side), regions(random, bounds, side)
    jk = np.array([correlations(d[labels_d != k], random[labels_r != k], edges, methods)
                   for k in range(side**2)])
    valid = np.all(np.isfinite(jk), axis=0)
    variance = np.full_like(center, np.nan)
    variance[valid] = (side**2-1)/side**2 * np.sum(
        (jk[:, valid]-np.mean(jk[:, valid], axis=0))**2, axis=0)
    return center, variance


def run(args, selected, parser):
    required = [args.x, args.y, args.ra_error, args.dec_error]
    try:
        raw = np.array([[float(row[k]) for k in required] for row in selected])
    except (KeyError, ValueError, TypeError) as exc:
        parser.error(f'Correlation requires finite numeric coordinates and errors: {exc}')
    if raw.shape != (len(selected), 4) or len(raw) < 3:
        parser.error('Correlation needs at least three selected sources')
    if not np.isfinite(raw).all() or (raw[:, 2:] < 0).any() or (abs(raw[:, 1]) > 90).any():
        parser.error('Invalid coordinates or positional errors (must be finite, errors >= 0)')
    data, errors = raw[:, :2].copy(), raw[:, 2:].copy()
    if args.error_unit == 'arcsec':
        errors /= 3600
    # Unwrap at the largest circular gap, allowing catalogues across RA=0.
    ra = data[:, 0] % 360
    ordered = np.sort(ra)
    gaps = np.diff(np.r_[ordered, ordered[0]+360])
    start = ordered[(np.argmax(gaps)+1) % len(ordered)]
    data[:, 0] = (ra-start) % 360 + start
    lo, hi = data[:, 0].min(), data[:, 0].max()
    slo, shi = np.sin(np.deg2rad(data[:, 1])).min(), np.sin(np.deg2rad(data[:, 1])).max()
    if hi <= lo or shi <= slo:
        parser.error('Selected catalogue must span both RA and DEC')
    bounds = lo, hi, slo, shi
    if args.random:
        with args.random.open(newline='') as f:
            random = np.array([[float(row[args.x]), float(row[args.y])] for row in csv.DictReader(f)])
        if random.ndim != 2 or len(random) < 2 or not np.isfinite(random).all() or (abs(random[:, 1]) > 90).any():
            parser.error('Random catalogue requires at least two valid RA/DEC positions')
        # Keep reference points just outside a selected class's RA range on
        # the same branch, rather than wrapping them a full turn away.
        midpoint = (lo+hi)/2
        random[:, 0] = (random[:, 0]-midpoint+180) % 360 + midpoint-180
    else:
        print('NOTE: using a uniform spherical RA/DEC bounding box; survey mask/completeness are not modelled.')
        rng = np.random.default_rng(args.seed)
        random = np.column_stack((rng.uniform(lo, hi, args.random_factor*len(data)),
                                  np.rad2deg(np.arcsin(rng.uniform(slo, shi, args.random_factor*len(data))))))
    side = args.jackknife_side
    if args.random:
        bounds = (min(lo, random[:, 0].min()), max(hi, random[:, 0].max()),
                  min(slo, np.sin(np.deg2rad(random[:, 1])).min()),
                  max(shi, np.sin(np.deg2rad(random[:, 1])).max()))
    labels = regions(data, bounds, side)
    if len(np.unique(labels)) != side**2:
        parser.error('Some jackknife regions contain no selected sources; reduce --jackknife-side')
    if args.theta_min is None or args.theta_max is None:
        data_min, data_max = angular_limits(data)
    low = data_min if args.theta_min is None else args.theta_min
    high = data_max if args.theta_max is None else args.theta_max
    theta, centers = angular_bins(low, high, args.bins, args.bintype, data=data)
    edges = 2*np.sin(np.deg2rad(theta)/2)
    # count_neighbors bins are (low, high]; include both outer endpoints.
    edges[0] = np.nextafter(edges[0], -np.inf)
    edges[-1] = np.nextafter(edges[-1], np.inf)
    methods = METHODS if args.correlation == 'all' else [args.correlation]
    cpu = max(1, (os.cpu_count() or 1)-2)
    workers = args.parallel if args.parallel is not None else (1 if args.nreal == 1 else min(args.nreal, cpu))
    workers = min(workers, args.nreal)
    print(f'{len(data):,} data, {len(random):,} random; {args.nreal} realizations; {workers} workers; {side**2} jackknife regions')
    print(f'{args.bins} {args.bintype} bins: {low:.8g} to {high:.8g} degrees (fixed across realizations)')
    if args.correct_finite:
        print(f'Finite correction: leading-order integral constraint, power-law slope {args.ic_slope}; diagonal-error fit.')
    if args.estimate:
        # Bounded pilot: no complete realization, jackknife, or outputs.
        nd, nr = min(len(data), 300), min(len(random), 1500)
        t0 = time.perf_counter()
        correlations(data[:nd], random[:nr], edges, methods)
        elapsed = time.perf_counter()-t0
        scale = (len(data)**2+len(random)**2+len(data)*len(random))/(nd**2+nr**2+nd*nr)
        seconds = elapsed*scale*(side**2+1)*args.nreal/workers
        if args.correct_finite:
            seconds += elapsed*scale*4  # rough extra full-footprint RR integration
        worker_bytes = 256*(len(data)+len(random)) + 8*args.bins*len(methods)*(side**2+2)
        peak = 100*1024**2 + workers*(80*1024**2+worker_bytes) + raw.nbytes
        if args.bintype == 'equal-count':
            peak = max(peak, 100*1024**2 + 24*len(data)*(len(data)-1)/2)
        disk = args.bins*len(methods)*500 + 1024
        print('Approximate planning estimates from a bounded pair-count pilot (not guarantees):')
        print(f'Full wall time: ~{seconds:.2f} s; conservative planning allowance: ~{seconds*5:.2f} s')
        print(f'Peak aggregate RAM: ~{peak/1024**2:.1f} MiB; planning allowance: ~{peak*2/1024**2:.1f} MiB')
        print(f'Total final disk: ~{disk/1024**2:.2f} MiB; peak disk allowance: ~{disk*2/1024**2:.2f} MiB (no pair lists stored)')
        print('Runtime depends on geometry and binning; no strict maximum can be predicted. No output files written.')
        return
    jobs = [(data, errors, random, edges, methods, bounds, side, s)
            for s in np.random.SeedSequence(args.seed).spawn(args.nreal)]
    def collect(iterator):
        results = []
        for i, result in enumerate(iterator, 1):
            results.append(result)
            if i % 16 == 0 or i == args.nreal:
                print(f'Completed {i}/{args.nreal} realizations', flush=True)
        return results
    if workers == 1:
        results = collect(map(realization, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = collect(pool.map(realization, jobs))
    values, variances = map(np.array, zip(*results))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        mean = np.nanmean(values, axis=0)
        std = np.nanstd(values, axis=0, ddof=1) if args.nreal > 1 else np.where(np.isfinite(mean), 0., np.nan)
        sample = np.sqrt(np.nanmean(variances, axis=0))
    total = np.sqrt(std**2+sample**2)
    uncorrected = mean.copy()
    corrections = np.zeros(len(methods))
    correction_errors = np.zeros(len(methods))
    amplitudes = np.full(len(methods), np.nan)
    if args.correct_finite:
        template, constant = ic_template(random, theta, args.ic_slope)
        for m, method in enumerate(methods):
            amplitude, h = fit_integral_constraint(mean[m], total[m], template, constant)
            amplitudes[m] = amplitude
            corrections[m] = amplitude*constant
            active = h != 0
            correction_errors[m] = np.sqrt(np.sum((h[active]*total[m,active])**2))
            # Linear propagation includes covariance of each bin with its
            # fitted offset, under an explicitly diagonal input covariance.
            def propagate(error):
                variance = error**2
                return np.sqrt(np.maximum(0, variance + 2*h*variance + np.sum(h[active]**2*variance[active])))
            std[m], sample[m] = propagate(std[m]), propagate(sample[m])
            mean[m] += corrections[m]
            print(f'{method}: added IC={corrections[m]:.6g}; fitted A={amplitude:.6g}')
        total = np.sqrt(std**2+sample**2)
    control = random_control(random, len(data), edges, args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['estimator', 'theta_low_deg', 'theta_high_deg', 'theta_center_deg',
                         'correlation_mean', 'realization_std', 'sample_variance_error',
                         'combined_error', 'n_valid_realizations', 'n_valid_jackknife_realizations', 'bintype',
                         'random_correlation', 'random_estimator', 'sample_label',
                         'uncorrected_mean', 'finite_correction', 'finite_correction_error',
                         'ic_slope', 'ic_amplitude', 'finite_correction_model', 'error_model'])
        for m, method in enumerate(methods):
            for b in range(args.bins):
                writer.writerow([method, theta[b], theta[b+1], centers[b], mean[m,b], std[m,b],
                                 sample[m,b], total[m,b], np.isfinite(values[:,m,b]).sum(),
                                 np.isfinite(variances[:,m,b]).sum(), args.bintype,
                                 control[b], 'landy-szalay',
                                 ', '.join(args.classes) if args.classes else 'All sources',
                                 uncorrected[m,b], corrections[m], correction_errors[m],
                                 args.ic_slope if args.correct_finite else '', amplitudes[m],
                                 'leading-order-power-law-IC' if args.correct_finite else 'none',
                                 'diagonal-propagation-fixed-slope' if args.correct_finite else 'positional-plus-jackknife'])
    print(f'Wrote {args.output}')
    print('Combined error is quadrature of positional scatter and jackknife error, an approximate combination.')
