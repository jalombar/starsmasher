#!/usr/bin/env python3
"""StarSmasher test suite.

Runs short calculations and checks them against expectations that must hold,
rather than against stored output.  See tests/README.md.
"""
import argparse, csv, glob, hashlib, math, os, random, re, shutil, signal, struct, subprocess, sys, tempfile, time, traceback

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC  = os.path.join(ROOT, 'parallel_bleeding_edge', 'src')

class Fail(Exception):
    pass

class Skip(Exception):
    """The test cannot say anything here (a missing build option or library)."""

# ---------------------------------------------------------------- helpers ---

def sh(cmd, cwd=None, timeout=1800, check=True, kill_group=False, env=None):
    if kill_group:
        # a run that hangs (the ranks wait for each other) is killed with its ranks, not only mpirun, which would leave them spinning
        q = subprocess.Popen(cmd, cwd=cwd, shell=isinstance(cmd, str), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             text=True, start_new_session=True, env=env)
        try:
            out, err = q.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(q.pid, signal.SIGKILL)
            q.communicate()
            raise
        p = subprocess.CompletedProcess(cmd, q.returncode, out, err)
    else:
        p = subprocess.run(cmd, cwd=cwd, shell=isinstance(cmd, str),
                           capture_output=True, text=True, timeout=timeout, env=env)
    if check and p.returncode != 0:
        raise Fail('command failed: %s\n%s' % (cmd, (p.stderr or p.stdout)[-1500:]))
    return p

def build(target='gpu', base=None, hdf5=False):
    """Build in a copy of the source tree, never in the repository itself.

    Building in place would leave object files, .mod files and executables
    scattered through parallel_bleeding_edge/, which is both untidy and a
    trap for anyone who then runs `git add -A`.
    """
    work = os.path.join(base, 'build-%s' % target, 'src')
    shutil.copytree(SRC, work)
    p = sh('make %s%s' % ('' if target == 'gpu' else target,
                          ' HDF5=1' if hdf5 else ''), cwd=work, check=False)
    parent = os.path.dirname(work)
    exe = [os.path.join(parent, f) for f in os.listdir(parent)
           if f.endswith('_%s_sph' % target)]
    if not exe:
        raise Fail('build produced no _%s_sph executable\n%s'
                   % (target, (p.stdout + p.stderr)[-1500:]))
    return exe[0]

def sph_input(cpu=False, **kw):
    # STARSMASHER_TEST_EXTRA="ngravtree=1,treeacc=0.45" adds namelist entries to every run (the
    # settings of a test win), to run the suite with another gravity solver; the reference values
    # of the tests are not changed
    for item in filter(None, os.environ.get('STARSMASHER_TEST_EXTRA', '').split(',')):
        k, v = item.split('=', 1)
        kw.setdefault(k.strip(), v.strip())
    # the CPU build cannot do ngravtree=2 (the visit of the tree on the GPUs): it gets ngravtree=1,
    # which has the same physics
    if cpu and str(kw.get('ngravtree', '')).strip() == '2':
        kw['ngravtree'] = '1'
    body = '\n'.join(' %s=%s,' % (k, v) for k, v in kw.items())
    return ' &input\n%s\n &end\n' % body

def run(exe, workdir, np=4, init="'1es'", timeout=1800, threads=None, **settings):
    # threads: OpenMP threads of each rank for this run (the default is OMP_NUM_THREADS of the environment)
    env = None
    if threads:
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    os.makedirs(workdir, exist_ok=True)
    shutil.copy(exe, os.path.join(workdir, 'run_sph'))
    open(os.path.join(workdir, 'sph.init'), 'w').write(
        ' &INITT\n INAME=%s\n &END\n' % init)
    open(os.path.join(workdir, 'sph.input'), 'w').write(
        sph_input(cpu=exe.endswith('_cpu_sph'), **settings))
    p = sh(['mpirun', '--oversubscribe'] + (['--bind-to', 'none'] if threads else []) + ['-np', str(np), './run_sph'],
           cwd=workdir, timeout=timeout, check=False, kill_group=True, env=env)
    return p, os.path.join(workdir, 'energy0.sph')

def energies(path):
    """Rows of energy0.sph as (t, W, T, U, Etot)."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        raise Fail('no energy0.sph was written')
    rows = []
    for line in open(path):
        f = line.split()
        if len(f) >= 5:
            try:
                rows.append(tuple(float(x.replace('D', 'E')) for x in f[:5]))
            except ValueError:
                pass
    if not rows:
        raise Fail('energy0.sph contained no usable rows')
    return rows

def close(a, b, tol, what):
    if b == 0:
        raise Fail('%s: reference value is zero' % what)
    rel = abs(a - b) / abs(b)
    if rel > tol:
        raise Fail('%s: got %.8g, expected %.8g (relative %.2e > %.2e)'
                   % (what, a, b, rel, tol))
    return rel

def energy_words(path):
    """The first five words of each row of energy0.sph as written (t, W, T, U, Etot), for the comparisons that are made in units of the last printed digit."""
    rows = []
    if os.path.exists(path):
        for line in open(path):
            f = line.split()
            if len(f) >= 5:
                rows.append(f[:5])
    return rows

def last_digit(word):
    """The value of the last digit of a number as the Fortran of energy0.sph prints it (7 digits: -0.1714286, 0.8571429E-01): 1e-7 and 1e-8 there."""
    mant, _, ex = word.upper().replace('D', 'E').partition('E')
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    return 10.0 ** (int(ex or 0) - dec)

def close_digits(a, b, units, what):
    """a and b are numbers as written in energy0.sph: they must differ by at most `units` units of the last printed digit (of the larger one)."""
    d = abs(float(a.upper().replace('D', 'E')) - float(b.upper().replace('D', 'E'))) / max(last_digit(a), last_digit(b))
    if d > units * (1.0 + 1e-9):
        raise Fail('%s: %s and %s differ by %.2f units of the last printed digit (limit %g)' % (what, a, b, d, units))
    return d

# ------------------------------------------------------------------ tests ---
# A polytrope small enough to finish quickly but large enough to be meaningful.
POLY = dict(n=10000, tf=10, dtout=1, nrelax=1, treloff=0,
            starmass='0.2d0', starradius='0.2d0', ngravprocs=1)

def t_virial(ctx):
    """A relaxed n=1.5 polytrope has W = -3/(5-n) GM^2/R and U = -W/2."""
    _, e = run(ctx.exe, ctx.dir('virial'), np=ctx.np, **POLY)
    t, W, T, U, Etot = energies(e)[0]
    M = R = 0.2
    expected_W = -3.0 / (5.0 - 1.5) * M * M / R
    close(W, expected_W, 1e-3, 'gravitational potential energy')
    close(U, -W / 2.0, 1e-3, 'internal energy (virial theorem)')
    return 'W=%.6f (theory %.6f), U=%.6f (-W/2=%.6f)' % (W, expected_W, U, -W/2)

def t_energy(ctx):
    """Total energy is conserved through the run."""
    _, e = run(ctx.exe, ctx.dir('energy'), np=ctx.np, **POLY)
    rows = energies(e)
    first, last = rows[0][4], rows[-1][4]
    rel = close(last, first, 1e-3, 'total energy drift')
    return 'Etot %.8g -> %.8g over %d rows (drift %.2e)' % (first, last, len(rows), rel)

def t_quiet(ctx):
    """A relaxed star stays put: kinetic energy stays negligible."""
    _, e = run(ctx.exe, ctx.dir('quiet'), np=ctx.np, **POLY)
    rows = energies(e)
    T, U = rows[-1][2], rows[-1][3]
    if abs(T) > 1e-3 * abs(U):
        raise Fail('kinetic energy %.3e is not negligible against internal %.3e' % (T, U))
    return 'final T=%.3e, which is %.1e of U' % (T, abs(T / U))

def t_ranks(ctx):
    """The answer must not depend on the number of MPI ranks."""
    out = {}
    for np_ in (1, ctx.np):
        _, e = run(ctx.exe, ctx.dir('ranks%d' % np_), np=np_, **POLY)
        out[np_] = energies(e)[0]
    a, b = out[1], out[ctx.np]
    for i, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
        close(b[i], a[i], 1e-6, '%s at np=%d vs np=1' % (name, ctx.np))
    return 'np=1 and np=%d agree on W, U and Etot to 1e-6' % ctx.np

def tree2_extra():
    """True when STARSMASHER_TEST_EXTRA asks for ngravtree=2 or -1, or for nfast=1: the GPU build then runs the tree on the GPU
    (with -1, below ngravtreeauto, the direct sum) and the CPU build the tree on the CPUs (ngravtree=1), which
    differ by the rounding of the float arithmetic (and by the error of the tree).  The stars that the two builds
    make in the relaxation differ by that, amplified by the opening of the nodes (a tree force is not continuous
    in the positions), so cpu_gpu and block_cpu_gpu compare them with wider limits: 5e-6 and 2e-4, against 1e-6
    and 1e-5 for the direct sum.  The worst differences measured in sixteen runs (the star of 2000 and of 10000
    particles, 2 and 4 ranks, with and without OpenMP, ngravtree=2 and -1) are 1.2e-6 in cpu_gpu and 5.6e-5 in
    block_cpu_gpu."""
    e = os.environ.get('STARSMASHER_TEST_EXTRA', '').replace(' ', '')
    return 'ngravtree=2' in e or 'ngravtree=-1' in e or 'nfast=1' in e


def t_cpu_gpu(ctx):
    """The CPU and GPU builds must agree."""
    if not ctx.cpu_exe:
        raise Fail('no CPU build available (pass --with-cpu to build one)')
    res = {}
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        _, e = run(exe, ctx.dir('cpugpu_' + tag), np=ctx.np, **POLY)
        res[tag] = energies(e)[0]
    tol = 5e-6 if tree2_extra() else 1e-6
    for i, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
        close(res['cpu'][i], res['gpu'][i], tol, '%s, cpu vs gpu' % name)
    return 'cpu and gpu agree on W, U and Etot to %.0e' % tol

def t_block_cpu_gpu(ctx):
    """With block timesteps the CPU and GPU builds must agree.

    An unrelaxed polytrope run dynamically puts its particles on several
    timestep bins, so most substeps have only some particles active.  The GPU
    build then computes gravity on the active particles only, and the CPU
    build does the same with its own active-set sum.
    """
    if not ctx.cpu_exe:
        raise Fail('no CPU build available (pass --with-cpu to build one)')
    s = dict(POLY, nrelax=0, nblock=1, tf=1, dtout=0.5)
    res = {}
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        d = ctx.dir('block_cpugpu_' + tag)
        p, e = run(exe, d, np=ctx.np, **s)
        log = os.path.join(d, 'log0.sph')
        text = open(log).read() if os.path.exists(log) else ''
        active = [float(x) for x in re.findall(r'mean active=\s*(\S+)', text)]
        hist = re.findall(r'bin histogram \(bins 0\.\.finest\):([\d\s]+)', text)
        if not active or not hist:
            raise Fail('the %s run wrote no block sync lines\n' % tag + p.stdout[-800:])
        ntot = sum(int(x) for x in hist[0].split())
        if min(active) >= ntot:
            raise Fail('every particle was active in every substep (%s build), so '
                       'the active-particle gravity was never used' % tag)
        res[tag] = energies(e), min(active) / ntot
    rows, frac = res['gpu']
    close(rows[-1][4], rows[0][4], 1e-3, 'total energy with block steps (gpu)')
    tol = 2e-4 if tree2_extra() else 1e-5
    for i, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
        close(res['cpu'][0][-1][i], rows[-1][i], tol, '%s at t=%g, cpu vs gpu' % (name, rows[-1][0]))
    return ('t=%g: cpu and gpu agree on W, U and Etot to %.0e '
            '(as few as %.0f%% of particles active per substep)' % (rows[-1][0], tol, 100 * frac))

def t_gpu_hilo(ctx):
    """GPU gravity with ngravhilo=1 (the default) and 0 agrees for one star.

    A single star sits on the reference point, where the float remainders of
    the positions change the forces only in the last digits, so both settings
    must give the same answer.  This keeps ngravhilo=0 from going stale.
    """
    res = {}
    for flag in (1, 0):
        _, e = run(ctx.exe, ctx.dir('hilo%d' % flag), np=ctx.np, ngravhilo=flag, **POLY)
        res[flag] = energies(e)[0]
    for i, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
        close(res[0][i], res[1][i], 1e-6, '%s, ngravhilo=0 vs 1' % name)
    return 'ngravhilo=0 and 1 agree on W, U and Etot to 1e-6'

def t_gpu_tree(ctx):
    """The tree gravity on the GPU (ngravtree=2) agrees with the tree on the CPUs (ngravtree=1).

    For the same opening angle and leaf size the two have the same physics (the criterion, the
    Taylor series of the far field, the pair formula), so the accelerations, the potentials and the
    energies of the same stars differ by rounding only: the GPU does the arithmetic in float.  They
    are compared on the same state: a star is relaxed once, and each solver starts from that
    snapshot (as the test startfiles does with tri).  Two stars made in two runs would not do: a
    tree force is not continuous in the positions (a node is opened or not), so two runs that
    differ by rounding follow different paths, and the stars they make differ by the error of the
    tree.
    """
    d = ctx.dir('gputree_relax')
    s = dict(POLY); s['tf'] = 2; s['dtout'] = 1; s['n'] = 2000
    p, e = run(ctx.exe, d, np=ctx.np, **s)
    snaps = sorted(glob.glob(os.path.join(d, 'out*.sph')))
    if not snaps:
        raise Fail('the relaxation produced no snapshot to use as a start file\n'
                   + (p.stdout + p.stderr)[-800:])
    m = POLY['starmass'].replace('d0', '')
    res = {}
    raw = {}
    # gpuh: the same on the GPU with a threshold so low that most leaves take the path of the leaves
    # with a very long list (divided in chunks), see grav_tree_gpu.cu; gpuh2: again, the chunks go to
    # other warps
    for tag, nt in (('cpu', 1), ('gpu', 2), ('gpuh', 2), ('gpuh2', 2)):
        d2 = ctx.dir('gputree_' + tag)
        for name in ('body_one.sph', 'body_two.sph', 'body_three.sph'):
            shutil.copy(snaps[-1], os.path.join(d2, name))
        open(os.path.join(d2, 'three_bodies.txt'), 'w').write(
            'triple:\n%s\n0.0 0.0 0.0\n0.0 0.0 0.0\n%s\n20.0 0.0 0.0\n0.0 0.3 0.0\n'
            '%s\n0.0 60.0 0.0\n-0.2 0.0 0.0\n' % (m, m, m))
        if tag.startswith('gpuh'):
            os.environ['STARSMASHER_TREE_HEAVY'] = '24'
        try:
            p2, e2 = run(ctx.exe, d2, np=ctx.np, init="'tri'", tf=0.05, dtout=0.05, nrelax=0,
                         startfile1="'body_one.sph'", startfile2="'body_two.sph'",
                         startfile3="'body_three.sph'", triplefile="'three_bodies.txt'",
                         ngravtree=nt, treeacc='0.4d0', nleafgrav=16, ngravprocs=1)
        finally:
            os.environ.pop('STARSMASHER_TREE_HEAVY', None)
        dump = os.path.join(d2, 'out0000.sph')
        if not os.path.exists(dump):
            raise Fail('the ngravtree=%d run wrote no dump\n' % nt + (p2.stdout + p2.stderr)[-800:])
        res[tag] = energies(e2), read_dump(dump, full=True)[1]
        raw[tag] = open(dump, 'rb').read()
    if raw['gpuh'] != raw['gpuh2']:
        raise Fail('two equal runs with the leaves divided in chunks differ')
    ec, dc = res['cpu']
    out = []
    for tag in ('gpu', 'gpuh'):
        eg, dg = res[tag]
        for i, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
            close(eg[0][i], ec[0][i], 1e-6, '%s at t=0, ngravtree=2 vs 1 (%s)' % (name, tag))
        # the two start from the same snapshot, so the positions are the same at the first dump
        # to the change of one step
        dx = max(abs(a[c] - b[c]) for a, b in zip(dc, dg) for c in (0, 1, 2))
        if dx > 1e-6:
            raise Fail('the two runs do not start from the same state (positions differ by %.2e)'
                       % dx)
        # the accelerations are compared with the scale of the gravity of a star, G M / R^2
        g0 = (float(POLY['starmass'].replace('d0', ''))
              / float(POLY['starradius'].replace('d0', '')) ** 2)
        n = len(dc)
        sq = mx = 0.0
        spot = 0.0
        for a, b in zip(dc, dg):
            d2s = (a[9] - b[9]) ** 2 + (a[10] - b[10]) ** 2 + (a[11] - b[11]) ** 2
            sq += d2s
            mx = max(mx, math.sqrt(d2s))
            spot += ((a[14] - b[14]) / a[14]) ** 2
        rms = math.sqrt(sq / n) / g0
        prms = math.sqrt(spot / n)
        # the limits are three times the worst difference measured in eight runs (2 and 4 ranks,
        # with and without OpenMP, ngravtree=2 and -1 in the environment): accelerations rms 9e-7,
        # max 5.5e-6 of G M / R^2, potentials 1.9e-8, energies identical
        if rms > 5e-6 or mx / g0 > 2e-5:
            raise Fail('accelerations differ (%s): rms %.2e, max %.2e of G M / R^2 '
                       '(limits 5e-6, 2e-5)' % (tag, rms, mx / g0))
        if prms > 1e-7:
            raise Fail('potentials differ (%s): rms relative %.2e (limit 1e-7)' % (tag, prms))
        out.append('%s: accelerations rms %.1e max %.1e of G M/R^2, potentials rms %.1e'
                   % (tag, rms, mx / g0, prms))
    return ('ngravtree=2 and 1 agree on the same state of %d particles (W, U, Etot to 1e-6), '
            'also with the leaves divided in chunks (gpuh) - ' % n) + '; '.join(out)

def t_guard_ngravprocs(ctx):
    """Requesting more gravity processes than GPUs must be clamped, not fatal."""
    s = dict(POLY); s['ngravprocs'] = -8; s['tf'] = 2
    p, e = run(ctx.exe, ctx.dir('ngrav'), np=ctx.np, **s)
    if not os.path.exists(e) or os.path.getsize(e) == 0:
        raise Fail('run with ngravprocs=-8 produced no output; it should have been '
                   'clamped to the number of GPUs present\n' + p.stdout[-800:])
    energies(e)
    return 'ngravprocs=-8 was clamped and the run completed'


def t_startfiles(ctx):
    """Bodies must be read from the names sph.input gives, not from fixed ones.

    Several setup routines used to open hardcoded file names, which meant a
    directory could only ever hold one calculation.  This relaxes a star, hands
    the same snapshot to `tri` three times under names that are deliberately not
    the defaults, and checks all three were read.  If a routine falls back to a
    hardcoded name the run cannot start, because no such file exists here.
    """
    import glob
    d = ctx.dir('startfiles')
    s = dict(POLY); s['tf'] = 2; s['dtout'] = 1; s['n'] = 2000
    p, e = run(ctx.exe, d, np=ctx.np, **s)
    snaps = sorted(glob.glob(os.path.join(d, 'out*.sph')))
    if not snaps:
        raise Fail('the relaxation produced no snapshot to use as a start file\n'
                   + p.stdout[-800:])
    # A fresh directory for the second run.  The relaxation leaves a
    # restartrad.sph behind, and the code picks that up automatically, so
    # reusing the directory would silently resume the relaxation instead of
    # running tri at all.
    d2 = ctx.dir('startfiles_tri')
    os.makedirs(d2, exist_ok=True)
    for name in ('body_one.sph', 'body_two.sph', 'body_three.sph'):
        shutil.copy(snaps[-1], os.path.join(d2, name))

    # tri checks each mass against the start file to one part in 1e8, and all
    # three bodies here are the same relaxed POLY star.
    m = POLY['starmass'].replace('d0', '')
    open(os.path.join(d2, 'three_bodies.txt'), 'w').write(
        'triple:\n%s\n0.0 0.0 0.0\n0.0 0.0 0.0\n'
        '%s\n20.0 0.0 0.0\n0.0 0.3 0.0\n'
        '%s\n0.0 60.0 0.0\n-0.2 0.0 0.0\n' % (m, m, m))

    p2, _ = run(ctx.exe, d2, np=ctx.np, init="'tri'",
                tf=0.1, dtout=0.1, nrelax=0,
                startfile1="'body_one.sph'",
                startfile2="'body_two.sph'",
                startfile3="'body_three.sph'",
                triplefile="'three_bodies.txt'")
    log = os.path.join(d2, 'log0.sph')
    text = open(log).read() if os.path.exists(log) else p2.stdout
    m = re.search(r'triple:\s*n=\s*(\d+)\s*ntot=\s*(\d+)', text)
    if not m:
        raise Fail('tri did not report a particle count; it probably could not '
                   'open one of the start files\n' + text[-800:])
    ntot = int(m.group(2))
    if ntot % 3 != 0:
        raise Fail('tri read %d particles, which is not three equal bodies' % ntot)
    return 'tri read three bodies (%d particles) from non-default file names' % ntot

# ------------------------------------------------------- periodic boxes ---
#
# A periodic run starts from particles written by a script (iname='pbx'), in
# the out*.sph layout: a header record, one record per particle, and ntot
# again.  These helpers write and read that layout with nothing but struct.

HEADER_FMT = '<2i5d2id i3d2i3di d i3d'
PART_FMT = '<16d i d'

def write_dump(path, parts):
    """parts: list of dicts with x,y,z,am,hp,u and optionally vx,vy,vz."""
    def rec(f, b):
        f.write(struct.pack('<i', len(b)) + b + struct.pack('<i', len(b)))
    hdr = struct.pack(HEADER_FMT, len(parts), 23, 0, 0, 0, 0, 0, 0, 0, 0,
                      3, 1, 2, 1e30, 0, 0, 1e30, 0, 0, 0, 0, 0, 0, 0, 0)
    with open(path, 'wb') as f:
        rec(f, hdr)
        for p in parts:
            rec(f, struct.pack(PART_FMT, p['x'], p['y'], p['z'], p['am'], p['hp'],
                               1.0, p.get('vx', 0), p.get('vy', 0), p.get('vz', 0),
                               0, 0, 0, p['u'], 0, 0, 1.0, 0, 0))
        rec(f, struct.pack('<i', len(parts)))

def read_dump(path, full=False):
    """(t, list of (x, y, z, am, rho, vx, vy, vz, u)); with full, the first 16 doubles of every
    particle: x y z am hp rho vx vy vz vxdot vydot vzdot u udot grpot meanmolecular"""
    data = open(path, 'rb').read()
    n = struct.unpack_from('<i', data, 4)[0]
    t = struct.unpack_from('<d', data, 4 + 4 * 4 + 5 * 8)[0]
    pos = 4 + struct.unpack_from('<i', data, 0)[0] + 4
    out = []
    for _ in range(n):
        v = struct.unpack_from(PART_FMT, data, pos + 4)
        out.append(v[:16] if full else (v[0], v[1], v[2], v[3], v[5], v[6], v[7], v[8], v[12]))
        pos += struct.calcsize(PART_FMT) + 8
    return t, out

def hcp_box(nx, ny, nz, jitter, seed):
    """hcp lattice of unit spacing in a box commensurate with it (ny, nz
    even), centred on the origin, slightly jittered."""
    rng = random.Random(seed)
    L = (nx, ny * math.sqrt(3) / 2, nz * math.sqrt(2.0 / 3.0))
    pts = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                p = [i + 0.5 * (j % 2) + 0.5 * (k % 2),
                     (j + (k % 2) / 3.0) * math.sqrt(3) / 2,
                     k * math.sqrt(2.0 / 3.0)]
                pts.append([(p[d] + jitter * rng.uniform(-1, 1)) % L[d] - L[d] / 2
                            for d in range(3)])
    return pts, L

PBOX = dict(ngr=0, neos=0, gam='1.6666666666666667d0', nintvar=2, nrelax=0,
            startfile1="'box.sph'")

def t_periodic(ctx):
    """A periodic box conserves momentum and energy and has no seams at its faces."""
    d = ctx.dir('periodic')
    pts, L = hcp_box(10, 10, 10, 0.1, 1)
    rng = random.Random(2)
    n = len(pts)
    vel = [[rng.gauss(0, 0.05) for _ in range(3)] for _ in pts]
    mean = [sum(v[c] for v in vel) / n for c in range(3)]
    parts = [dict(x=p[0], y=p[1], z=p[2], am=L[0] * L[1] * L[2] / n, hp=1.0, u=1.0,
                  vx=v[0] - mean[0], vy=v[1] - mean[1], vz=v[2] - mean[2])
             for p, v in zip(pts, vel)]
    write_dump(os.path.join(d, 'box.sph'), parts)
    # cn1 is small so that the leapfrog's own truncation error, which with
    # the default takes ~5 steps across this box, does not mask the check
    s = dict(PBOX, tf=1, dtout=1, cn1=0.05, boxx=L[0], boxy=L[1], boxz=L[2])
    p, e = run(ctx.exe, d, np=ctx.np, init="'pbx'", **s)
    dumps = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
    if len(dumps) < 2:
        raise Fail('the periodic run wrote too few dumps\n' + p.stdout[-800:])
    t0, first = read_dump(os.path.join(d, dumps[0]))
    t1, last = read_dump(os.path.join(d, dumps[-1]))
    # momentum: every pair force is antisymmetric, so the total stays zero
    # to round-off however the particles move across the faces
    mtot = sum(q[3] for q in last)
    vrms = math.sqrt(sum(q[3] * (q[5] ** 2 + q[6] ** 2 + q[7] ** 2) for q in last) / mtot)
    pmax = max(abs(sum(q[3] * q[5 + c] for q in last)) for c in range(3))
    if pmax > 1e-10 * mtot * vrms:
        raise Fail('total momentum drifted to %.3e (scale %.3e)' % (pmax, mtot * vrms))
    rows = energies(e)
    dE = abs(rows[-1][4] - rows[0][4]) / abs(rows[0][4])
    close(rows[-1][4], rows[0][4], 1e-3, 'total energy')
    for q in last:
        if any(abs(q[c]) > L[c] / 2 * (1 + 1e-12) for c in range(3)):
            raise Fail('a particle left the box: %r' % (q[:3],))
    # a seam would show as a density step for particles near a face
    rho_face = [q[4] for q in first if any(abs(q[c]) > L[c] / 2 - 1 for c in range(3))]
    rho_in = [q[4] for q in first if all(abs(q[c]) < L[c] / 2 - 1 for c in range(3))]
    close(sum(rho_face) / len(rho_face), sum(rho_in) / len(rho_in), 0.01,
          'density near the faces against the interior')
    return ('t=%.2f: momentum %.1e of scale, dE/E=%.1e, face/interior density %.4f'
            % (t1, pmax / (mtot * vrms), dE,
               sum(rho_face) / len(rho_face) / (sum(rho_in) / len(rho_in))))

def t_periodic_block(ctx):
    """Block timesteps in a periodic box agree with shared ones and keep every particle in the box."""
    pts, L = hcp_box(10, 10, 10, 0.1, 4)
    n = len(pts)
    # a hot half drives a flow across the faces and puts the two halves on
    # different timestep bins, so that block steps really are mixed
    parts = [dict(x=p[0], y=p[1], z=p[2], am=L[0] * L[1] * L[2] / n, hp=1.0,
                  u=4.0 if p[0] > 0 else 1.0) for p in pts]
    out = {}
    for tag, nblock in (('shared', 0), ('block', 1)):
        d = ctx.dir('periodic_block_' + tag)
        write_dump(os.path.join(d, 'box.sph'), parts)
        s = dict(PBOX, tf=0.5, dtout=0.5, nblock=nblock, boxx=L[0], boxy=L[1], boxz=L[2])
        p, e = run(ctx.exe, d, np=ctx.np, init="'pbx'", **s)
        dumps = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if len(dumps) < 2:
            raise Fail('the %s run wrote too few dumps\n' % tag + p.stdout[-800:])
        out[tag] = read_dump(os.path.join(d, dumps[-1])), energies(e)
    (tb, last), rows = out['block']
    for q in last:
        if any(abs(q[c]) > L[c] / 2 * (1 + 1e-12) for c in range(3)):
            raise Fail('a particle left the box: %r' % (q[:3],))
    close(rows[-1][4], rows[0][4], 1e-2, 'total energy with block steps')
    (ts, ref), _ = out['shared']
    drho = sum(abs(a[4] - b[4]) / b[4] for a, b in zip(last, ref)) / n
    if drho > 0.01:
        raise Fail('block and shared steps differ in density by %.2e on average (t=%.3f, %.3f)'
                   % (drho, tb, ts))
    return ('t=%.2f: mean |rho_block-rho_shared|/rho = %.1e, dE/E=%.1e'
            % (tb, drho, abs(rows[-1][4] - rows[0][4]) / abs(rows[0][4])))

def t_guard_periodic(ctx):
    """A periodic box too small for the kernel stops with a message."""
    d = ctx.dir('guard_periodic')
    pts, L = hcp_box(4, 4, 4, 0.0, 3)
    parts = [dict(x=p[0], y=p[1], z=p[2], am=L[0] * L[1] * L[2] / len(pts), hp=1.0, u=1.0)
             for p in pts]
    write_dump(os.path.join(d, 'box.sph'), parts)
    s = dict(PBOX, tf=0.1, dtout=0.1, boxx=L[0], boxy=L[1], boxz=L[2])
    p, _ = run(ctx.exe, d, np=ctx.np, init="'pbx'", **s)
    text = p.stdout + p.stderr
    if 'exceeds periodic padding' not in text:
        raise Fail('expected the padding guard to stop the run\n' + text[-800:])
    return 'stopped with: search radius exceeds periodic padding'

# The automatic values (ngravtree=-1, ngpusph=-1).  The rule is in init.f (auto_limits, gravtree_auto, sph_auto) and in docs/source/using/gravity.rst; the limits, from the step times measured
# (relaxed Suns of 9966 to 499860 particles, 7 to 63 threads per rank, one rank with one GPU): the smallest star measured is 9966 particles, below it the choice of the earlier versions stays (the direct
# sum; ngpusph 7 with at most 8 threads per rank, 0 with 32 or more, in between 7 below 300000).  From there up, with one rank and one GPU:
#   ngravtree=-1 (ngravtreeauto=-1): the tree on the GPU from 9966 particles with ngpusph=-1 (the pair of the tree and ngpusph=7 is the fastest) or 3 or 7 written, from 25000 with ngpusph=1, from 75000 with ngpusph=0 and
#   48 threads or more (450000 with fewer); two GPUs (2 ranks): from 15000 with the SPH on the GPU, from 450000 with ngpusph 0 or 1; three or more GPUs (ranks x ngpuperrank): the tree from 9966 particles with one rank (ngpuperrank=4 in the cases, which need 4 GPUs
#   and are skipped on a machine with fewer) and from 99954 with several ranks (4 here), for every ngpusph; ngpuperrank=0 (not measured): from 299000
#   ngpusph=-1: with the tree 7; the direct sum on one GPU 7 with at most 8 threads, with 9 to 31 threads below 450000 particles, with 32 to 47 below 150000 and with 48 or more below 75000 (0 from there) for a GPU
#   of the strong class (100 multiprocessors or more, or not known), below 75000 and 40000 for one of the mid class (1 to 99; ngpuclass in sph.input writes the class, -1 reads it from the GPU, and the cases that
#   depend on it write it, so that they hold on any machine); on two GPUs 7 (1 from 450000); on three or more 7 whatever the number of particles; ngpuperrank=0 (not measured) 1
# (the rank counts of the cases do not depend on the --np of the suite.)  Each case is run with the automatic values, the pair that was chosen is read from log0.sph (and compared with the rule above), and the run is made again with that pair written by hand: the energies of
# every row and the bytes of every dump must be those of the automatic run.  The stars are polytropes of n particles (a few less come out of the lattice), a factor of 1.1 or more from the limit.
AUTO_CASES_GRAVITY = [   # (label, ranks, threads, n, written, wanted (ngravtree, ngpusph))
    ('both_small_1t',   1, 1, 5000,  {}, (0, 7)),
    ('both_big_1t',     1, 1, 14000, {}, (2, 7)),
    ('both_small_63t',  1, 63, 5000, {}, (0, 0)),
    ('both_big_63t',    1, 63, 14000, {}, (2, 7)),
    ('s0_75k_below',    1, 63, 60000, dict(ngpusph=0), (0, 0)),
    ('s0_75k_above',    1, 63, 90000, dict(ngpusph=0), (2, 0)),
    ('s0_1t_big',       1, 1, 14000, dict(ngpusph=0), (0, 0)),
    ('s1_below',        1, 1, 18000, dict(ngpusph=1), (0, 1)),
    ('s1_above',        1, 1, 33000, dict(ngpusph=1), (2, 1)),
    ('s7_small',        1, 1, 5000,  dict(ngpusph=7), (0, 7)),
    ('s7_big',          1, 1, 14000, dict(ngpusph=7), (2, 7)),
    ('s3_big',          1, 1, 14000, dict(ngpusph=3), (2, 3)),
    ('two_ranks_small', 2, 1, 12000, {}, (0, 7)),
    ('two_ranks_big',   2, 1, 18000, {}, (2, 7)),
    ('two_ranks_s7',    2, 1, 18000, dict(ngpusph=7), (2, 7)),
    ('two_ranks_s1',    2, 1, 33000, dict(ngpusph=1), (0, 1)),
    ('two_ranks_s0',    2, 1, 33000, dict(ngpusph=0), (0, 0)),
    ('four_ranks',      4, 1, 14000, {}, (0, 7)),
    ('four_ranks_small', 4, 1, 5000, {}, (0, 1)),
    ('four_ranks_below', 4, 1, 88000, {}, (0, 7)),
    ('four_ranks_above', 4, 1, 112000, {}, (2, 7)),
    ('four_devices_small', 1, 1, 5000, dict(ngpuperrank=4), (0, 1)),
    ('four_devices_big', 1, 1, 14000, dict(ngpuperrank=4), (2, 7)),
    ('four_devices_s0', 1, 1, 14000, dict(ngpuperrank=4, ngpusph=0), (2, 0)),
    ('ngpuperrank_0',   1, 1, 14000, dict(ngpuperrank=0), (0, 1)),
    ('nleafgrav_40',    1, 1, 14000, dict(nleafgrav=40), (0, 7)),
    ('no_gravity',      1, 1, 14000, dict(ngr=0), (0, 7)),
    ('user_below',      1, 1, 14000, dict(ngravtreeauto=20000), (0, 7)),
    ('user_above',      1, 1, 14000, dict(ngravtreeauto=10000), (2, 7)),
]
AUTO_CASES_SPH = [       # (label, ranks, threads, n, written, wanted ngpusph)
    ('direct_1t',         1, 1, 14000, dict(ngravtree=0), 7),
    ('direct_16t',        1, 16, 14000, dict(ngravtree=0), 7),
    ('direct_32t_small',  1, 32, 5000, dict(ngravtree=0), 0),
    ('direct_32t',        1, 32, 14000, dict(ngravtree=0), 7),
    ('direct_32t_below',  1, 32, 136000, dict(ngravtree=0, ngpuclass=2), 7),
    ('direct_32t_above',  1, 32, 166000, dict(ngravtree=0, ngpuclass=2), 0),
    ('direct_32t_mid_below', 1, 32, 68000, dict(ngravtree=0, ngpuclass=1), 7),
    ('direct_32t_mid_above', 1, 32, 83000, dict(ngravtree=0, ngpuclass=1), 0),
    ('direct_63t_below',  1, 63, 68000, dict(ngravtree=0, ngpuclass=2), 7),
    ('direct_63t_above',  1, 63, 83000, dict(ngravtree=0, ngpuclass=2), 0),
    ('direct_63t_mid_below', 1, 63, 36000, dict(ngravtree=0, ngpuclass=1), 7),
    ('direct_63t_mid_above', 1, 63, 44500, dict(ngravtree=0, ngpuclass=1), 0),
    ('direct_63t_small',  1, 63, 5000, dict(ngravtree=0), 0),
    ('direct_2_ranks',    2, 1, 14000, dict(ngravtree=0), 7),
    ('direct_2_ranks_small', 2, 1, 5000, dict(ngravtree=0), 1),
    ('direct_4_ranks',    4, 1, 14000, dict(ngravtree=0), 7),
    ('direct_4_ranks_small', 4, 1, 5000, dict(ngravtree=0), 1),
    ('direct_4_devices',  1, 1, 14000, dict(ngravtree=0, ngpuperrank=4), 7),
    ('direct_4_devices_small', 1, 1, 5000, dict(ngravtree=0, ngpuperrank=4), 1),
    ('direct_ngpuperrank_0', 1, 1, 14000, dict(ngravtree=0, ngpuperrank=0), 1),
    ('tree_gpu',          1, 1, 14000, dict(ngravtree=2, treeacc='0.5d0'), 7),
    ('tree_cpu',          1, 1, 14000, dict(ngravtree=1, treeacc='0.5d0'), 7),
    ('tree_4_ranks',      4, 1, 14000, dict(ngravtree=1, treeacc='0.5d0'), 7),
]

def periodic_box_setup(d):
    """The dump of a small periodic box (as t_periodic) in directory d; returns the settings of the run."""
    pts, L = hcp_box(10, 10, 10, 0.1, 1)
    n = len(pts)
    parts = [dict(x=q[0], y=q[1], z=q[2], am=L[0] * L[1] * L[2] / n, hp=1.0, u=1.0, vx=0.0, vy=0.0, vz=0.0) for q in pts]
    write_dump(os.path.join(d, 'box.sph'), parts)
    return dict(PBOX, tf=0.2, dtout=1, cn1=0.05, boxx=L[0], boxy=L[1], boxz=L[2])

def gpus_visible():
    """The number of GPUs the tests can use: CUDA_VISIBLE_DEVICES if it is set, else the lines of nvidia-smi -L; 0 if neither says (the cases that need several devices of one rank are skipped then)."""
    v = os.environ.get('CUDA_VISIBLE_DEVICES')
    if v is not None and v.strip():
        return len([x for x in v.split(',') if x.strip()])
    try:
        p = subprocess.run(['nvidia-smi', '-L'], capture_output=True, text=True, timeout=30)
        return len([l for l in p.stdout.splitlines() if l.startswith('GPU')])
    except Exception:
        return 0

def auto_read(d):
    """What the automatic values chose, read from log0.sph: (ngravtree, ngpusph, the text); a value that was written (not -1) is None."""
    log = os.path.join(d, 'log0.sph')
    text = open(log).read() if os.path.exists(log) else ''
    mg = re.search(r'gravity: ngravtree=-1 \(auto\):[^\n]*-> ngravtree=(\d)', text)
    ms = re.search(r'SPH on the GPU: ngpusph=-1 \(auto\):[^\n]*-> ngpusph=(\d+)', text)
    return (int(mg.group(1)) if mg else None), (int(ms.group(1)) if ms else None), text

def auto_case(ctx, exe, tag, np_, threads, n, written, wanted, base=None, init="'1es'", prep=None):
    """One configuration: the run with the automatic values (ngravtree and ngpusph -1 unless `written` gives them), the pair that it chose read from log0.sph and compared with `wanted` (an ngravtree, ngpusph
    pair, or one of them, or None), and then the same run with that pair written by hand: the energies of every row and the bytes of every dump must be the same.  Returns the pair, or None for a case that needs more threads than the build has (no OpenMP)."""
    settings = dict(ngravtree=-1, ngpusph=-1)
    settings.update(written)
    if base is None:
        base = dict(POLY, n=n, nrelax=0, tf=0.2, dtout=1, ngravprocs=1)
    res = {}
    chosen = None
    for mode in ('auto', 'hand'):
        st = dict(base, **settings)
        if mode == 'hand':
            st.update(ngravtree=chosen[0], ngpusph=chosen[1])
        d = ctx.dir('au_%s_%s' % (tag, mode))
        if prep:
            prep(d)
        p, e = run(exe, d, np=np_, threads=threads, init=init, **st)
        g, s, text = auto_read(d)
        if mode == 'auto':
            # a build without OpenMP (make OPENMP=0) has one thread per rank whatever OMP_NUM_THREADS says: a case that needs more threads cannot be tried there
            mt = re.search(r'OpenMP: P=\s*\d+ T=\s*(\d+)', text)
            if threads and threads > 1 and (int(mt.group(1)) if mt else 1) != threads:
                return None
            if (settings['ngravtree'] == -1 and g is None) or (settings['ngpusph'] == -1 and s is None):
                raise Fail('%s: log0.sph does not say what the automatic values chose\n%s' % (tag, (p.stdout + p.stderr)[-600:]))
            chosen = (g if g is not None else int(settings['ngravtree']), s if s is not None else int(settings['ngpusph']))
            if wanted is not None:
                want = tuple(w if w is not None else c for w, c in zip(wanted, chosen))
                if chosen != want:
                    line = [l for l in text.split('\n') if 'auto' in l and ('ngravtree=-1' in l or 'ngpusph=-1' in l)]
                    raise Fail('%s (%d ranks, %d threads, n=%d, written %s): chose ngravtree=%d ngpusph=%d, the rule says %d %d\n%s'
                               % (tag, np_, threads, n, written, chosen[0], chosen[1], want[0], want[1], '\n'.join(line)))
        names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        res[mode] = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
    if res['auto'] != res['hand']:
        raise Fail('%s: ngravtree=-1 / ngpusph=-1 do not give the bits of ngravtree=%d ngpusph=%d written by hand' % (tag, chosen[0], chosen[1]))
    return chosen

def t_gravity_auto(ctx):
    """ngravtree=-1 chooses the gravity from the particles, the threads, the ranks and the SPH, says so in log0.sph, and gives exactly the energies and dumps of the value it chose, set by hand.

    GPU build: with ngravtreeauto written the direct sum below it and the tree walked on the GPU from it up; with the default (ngravtreeauto=-1) the limits measured for the SPH that goes with the gravity
    (both automatic, ngpusph 0, 1, 3 and 7 written), one star below and one above each limit, with one rank and with several; CPU build: the tree on the CPUs.  Each choice is read from log0.sph, compared
    with the rule, and the run is made again with that choice written by hand: the energies of every row and the bytes of every dump must be the same.
    """
    out = []
    n = None
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        cpu = exe.endswith('_cpu_sph')
        if n is None:
            # the star has a few particles less than POLY['n'] (the lattice): read the number the code reports
            d0 = ctx.dir('auto_n')
            run(exe, d0, np=ctx.np, ngravtree=-1, ngravtreeauto=10 ** 9, **dict(POLY, tf=0.1, dtout=1))
            m0 = re.search(r'ngravtree=-1 \(auto\):[^\n]*N=(\d+)', open(os.path.join(d0, 'log0.sph')).read())
            if not m0:
                raise Fail('no "gravity: ngravtree=-1 (auto): N=..." line in log0.sph')
            n = int(m0.group(1))
        # ngravtreeauto written: the threshold is the user's, below it the direct sum, at it the tree
        for thr, want_gpu in ((n + 1, 0), (n, 2)):
            want = 1 if cpu else want_gpu
            s = dict(POLY, tf=1, dtout=1)
            d = ctx.dir('auto_%s_%d' % (tag, thr))
            p, e = run(exe, d, np=ctx.np, ngravtree=-1, ngravtreeauto=thr, **s)
            log = os.path.join(d, 'log0.sph')
            text = open(log).read() if os.path.exists(log) else ''
            m = re.search(r'gravity: ngravtree=-1 \(auto\):[^\n]*-> ngravtree=(\d)', text)
            if not m:
                raise Fail('%s build, ngravtreeauto=%d: no "gravity: ngravtree=-1 (auto)" line in '
                           'log0.sph\n' % (tag, thr) + (p.stdout + p.stderr)[-800:])
            if int(m.group(1)) != want:
                raise Fail('%s build, N=%d, ngravtreeauto=%d: chose ngravtree=%s, expected %d\n%s'
                           % (tag, n, thr, m.group(1), want, m.group(0)))
            if 'N=%d' % n not in m.group(0) and not cpu:
                raise Fail('the log line does not say N=%d: %s' % (n, m.group(0)))
            auto = energies(e)
            d2 = ctx.dir('hand_%s_%d' % (tag, thr))
            _, e2 = run(exe, d2, np=ctx.np, ngravtree=want, ngravtreeauto=thr, **s)
            if energies(e2) != auto:
                raise Fail('%s build, ngravtree=-1 and ngravtree=%d by hand do not give the same '
                           'energies' % (tag, want))
            out.append('%s N=%d thr=%d -> %d' % (tag, n, thr, want))
        # the default (ngravtreeauto=-1): the CPU build takes the tree on the CPUs, the GPU build the limits measured
        if cpu:
            chosen = auto_case(ctx, exe, 'cpu_default', 1, 1, 5000, dict(ngpusph=0), (1, None))
            out.append('cpu default -> %d' % chosen[0])
            continue
        ngpu = gpus_visible()
        for label, np_, threads, nn, written, wanted in AUTO_CASES_GRAVITY:
            if written.get('ngpuperrank', 1) > max(ngpu, 1):
                out.append('%s skipped (needs %d GPUs, %d here)' % (label, written['ngpuperrank'], ngpu))
                continue
            chosen = auto_case(ctx, exe, 'g_' + label, np_, threads, nn, written, wanted)
            if chosen is None:
                out.append('%s skipped (no OpenMP)' % label)
                continue
            out.append('%s -> %d,%d' % (label, chosen[0], chosen[1]))
        # a periodic box without gravity: the direct sum, and the SPH on the CPUs (the box is not done on the GPU)
        d0 = ctx.dir('au_pbox_setup')
        chosen = auto_case(ctx, exe, 'g_periodic_box', 1, 1, 0, {}, (0, 0), base=periodic_box_setup(d0), init="'pbx'", prep=periodic_box_setup)
        out.append('periodic_box -> %d,%d' % chosen)
    return 'chosen as the rule says and the same bits as by hand: ' + '; '.join(out)

def t_gpu_sph(ctx):
    """ngpusph=1 (the SPH on the GPU) gives exactly the bits of ngpusph=0, and ngpusphcheck=1 finds no difference.

    With bit 1 of ngpusph the smoothing lengths, the densities and the neighbour lists are solved and made on the
    GPU.  The energies of every row and the bytes of every dump must be those of ngpusph=0, on one rank and on
    several.  ngpusphcheck=1 makes the CPUs do the work too and stops the run at the first difference, so a run
    with it must also finish.  The CPU build has no GPU code: it must say so in log0.sph and give the same bits.
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        for np_ in (1, ctx.np):
            res = {}
            for mode, extra in (('0', dict(ngpusph=0)), ('1', dict(ngpusph=1)), ('1c', dict(ngpusph=1, ngpusphcheck=1))):
                d = ctx.dir('gs_%s_%d_%s' % (tag, np_, mode))
                p, e = run(exe, d, np=np_, **dict(POLY, tf=1, dtout=1, **extra))
                names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
                if not names:
                    raise Fail('%s build, np=%d, ngpusph mode %s: no dump was written\n%s' % (tag, np_, mode, (p.stdout + p.stderr)[-800:]))
                log = open(os.path.join(d, 'log0.sph')).read() if os.path.exists(os.path.join(d, 'log0.sph')) else ''
                if mode != '0':
                    want = 'ngpusph: h, rho and neighbour lists on the CPUs: this build has no GPU code' if tag == 'cpu' else 'ngpusph: h, rho and neighbour lists on the GPU'
                    if want not in log:
                        raise Fail('%s build, np=%d, ngpusph mode %s: log0.sph does not say "%s"' % (tag, np_, mode, want))
                res[mode] = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
            for mode in ('1', '1c'):
                if res['0'][0] != res[mode][0]:
                    raise Fail('%s build, np=%d: ngpusph mode %s changes the energies' % (tag, np_, mode))
                if res['0'][1] != res[mode][1]:
                    raise Fail('%s build, np=%d: ngpusph mode %s changes a dump' % (tag, np_, mode))
            out.append('%s np=%d: %d rows, %d dumps' % (tag, np_, len(res['0'][0]), len(res['0'][1])))
    return 'ngpusph=0, 1 and 1 with the check give the same bits: ' + '; '.join(out)

def moved(first, how):
    """The snapshot whose bytes are first, with the positions that how(x) gives (x: the positions of all)."""
    b = bytearray(first)
    pos0, size = struct.unpack_from('<i', b, 0)[0] + 12, struct.calcsize(PART_FMT) + 8
    x = [struct.unpack_from('<3d', b, pos0 + k * size) for k in range(struct.unpack_from('<i', b, 4)[0])]
    for k, y in enumerate(how(x)):
        struct.pack_into('<3d', b, pos0 + k * size, *y)
    return bytes(b)

def far_points(x):
    """One particle in 200 at 2 to 4 radii of the star: its sphere reaches a good part of it."""
    rng = random.Random(11)
    return [[c * (rng.uniform(0.4, 0.8) / math.sqrt(sum(v * v for v in q)) if k % 200 == 0 else 1) for c in q] for k, q in enumerate(x)]

def lost_points(x):
    """One particle in 1000 at 5 to 50 radii of the star: its sphere holds nearly all of it."""
    rng = random.Random(12)
    return [[c * (rng.uniform(1, 10) / math.sqrt(sum(v * v for v in q)) if k % 1000 == 0 else 1) for c in q] for k, q in enumerate(x)]

def clumped(x):
    """The 40, 150 and 400 particles nearest to three points, drawn 5 times nearer to them."""
    x = [list(q) for q in x]
    for m, c in ((40, (0.1, 0.0, 0.0)), (150, (-0.05, 0.09, 0.0)), (400, (0.0, -0.05, 0.08))):
        for k in sorted(range(len(x)), key=lambda k: sum((a - b) ** 2 for a, b in zip(x[k], c)))[:m]:
            x[k] = [b + 0.2 * (a - b) for a, b in zip(x[k], c)]
    return x

def one_step(ctx, tag, exe, env={}, files={}, **kw):
    """The snapshot after the first step of a run in whose folder the files (name: bytes) are: its bytes and its particles (read_dump with full).

    There is a dump after every step, and the first one is read.  A run whose tf is before the middle of its first step ends without having made it: it is done again with the dt that it has written.
    """
    saved = {k: os.environ.get(k) for k in env}
    for again in (False, True):
        d = ctx.dir(tag)
        for name, b in files.items():
            open(os.path.join(d, name), 'wb').write(b)
        os.environ.update(env)
        try:
            p, _ = run(exe, d, np=1, **dict(kw, dtout=-1))
        finally:
            for k, v in saved.items():
                os.environ.pop(k) if v is None else os.environ.update({k: v})
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        dt = re.search(r'trelax=.* dt= *([-+.0-9E]+)', open(os.path.join(d, 'log0.sph'), errors='replace').read()) if os.path.exists(os.path.join(d, 'log0.sph')) else None
        if f or again or not dt:
            break
        kw['tf'] = ('%.6e' % (0.6 * float(dt.group(1)))).replace('e', 'd')
    if p.returncode != 0 or not f:
        raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
    return open(os.path.join(d, f[0]), 'rb').read(), read_dump(os.path.join(d, f[0]), full=True)[1]

def step_off(a, b):
    """The largest differences of h and of rho (relative) between the particles a and b, and those of the acceleration and of du/dt, relative to the largest in a."""
    off = []
    for i in (4, 5, slice(9, 12), slice(13, 14)):
        x, y = [[q[i] if isinstance(i, slice) else (q[i],) for q in r] for r in (a, b)]
        size = [max(abs(w) for w in q) for q in x]
        if isinstance(i, slice):
            size = [max(size)] * len(size)
        off.append(max(max(abs(v - w) for v, w in zip(p, q)) / z for p, q, z in zip(x, y, size)))
    return off

def t_gpu_search(ctx):
    """The search of the neighbours on the GPU gives the bits of the CPU where the particles are far from even.

    The 32 threads of a warp look for the neighbours of their particles together, so what one of them needs changes what the others visit.  Three snapshots are made from a polytrope: 'far', with
    one particle in 200 moved to 2 to 4 radii of the star (their spheres reach a good part of it), 'clumps', with the 40, 150 and 400 particles nearest to three points drawn 5 times nearer to
    them (some have more candidates than the GPU takes and are left to the CPU), and 'few', a star of 300 particles.  From each of them a few steps are made with the smoothing lengths and the lists of the CPUs (ngpusph=0), of the GPU (1) and of
    the GPU with the check of every particle (ngpusphcheck=1), then with the forces on the GPU too, without and with the Verlet lists (3 and 7): the energies and the dumps of 1 must be those of 0,
    and those of 7 the ones of 3.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf='0.012d0', dtout='0.003d0')
    def go(tag, start=None, **kw):
        d = ctx.dir('gq_%s' % tag)
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start)
        p, e = run(ctx.exe, d, np=1, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], log
    first = go('start')[1][0][1]
    out = []
    for name, start, kw in (('far', moved(first, far_points), {}), ('clumps', moved(first, clumped), {}), ('few', None, dict(n=300))):
        res = {m: go('%s_%s' % (name, m), start, ngpusph=int(m[0]), ngpusphskin='0.05d0', **dict(kw, **({'ngpusphcheck': 1} if m == '1c' else {}))) for m in ('0', '1', '1c', '3', '7')}
        if 'ngpusph: h, rho and neighbour lists on the GPU' not in res['1'][2]:
            raise Fail('%s: log0.sph does not say that the smoothing lengths are solved on the GPU' % name)
        for a, b in (('0', '1'), ('0', '1c'), ('3', '7')):
            if res[a][0] != res[b][0] or res[a][1] != res[b][1]:
                raise Fail('%s: ngpusph mode %s does not give the energies and the dumps of %s' % (name, b, a))
        out.append('%s: %d dumps' % (name, len(res['0'][1])))
    return 'the GPU gives the bits of the CPUs where the particles are far from even: ' + '; '.join(out)

def with_h(first, how):
    """The snapshot whose bytes are first, with the smoothing lengths how(k, h) (k: the number of the particle, h: what it has)."""
    b = bytearray(first)
    pos0, size = struct.unpack_from('<i', b, 0)[0] + 12, struct.calcsize(PART_FMT) + 8
    for k in range(struct.unpack_from('<i', b, 4)[0]):
        struct.pack_into('<d', b, pos0 + k * size + 32, how(k, struct.unpack_from('<d', b, pos0 + k * size + 32)[0]))
    return bytes(b)

def t_h_search(ctx):
    """The smoothing lengths are found also from guesses that are far from them.

    The guess of h is that of the step before, or of the start file.  In the start file of a star the h of one particle in 50 is made 30 or 1e5 times larger ('large', 'huge'; 'all large': 30 times for all of them), 1e5 or 1e12 times smaller ('small', 'tiny'), or 30 and 12.3 times larger
    and 1e5 and 33 times smaller for four in 50 ('both'), or the run has a floor of h, hfloor, that is larger than some of the smoothing lengths of the file or than all of them, as when the file was written without
    it.  The first step must end (the search used to step down to an h of 0 and go on for ever), and its smoothing lengths and densities must be those found from the right guesses, to 1e-6: with the floor, the right
    guesses are what the first run found.  The GPU (ngpusph=1) must give the bytes of the CPUs (0), and in single precision (ngpusph=7, ngpusphprec=2) the same h and rho to 1e-5.  Where there is nothing to find the
    run must stop and say so: a guess of 0 (without gravity), and a star of 20 particles, fewer than nnopt.
    """
    out = []
    base = dict(POLY, n=2000, nrelax=0, tf='0.02d0', ngpusph=0, timeout=120)
    def step(tag, exe, **kw):
        try:
            return one_step(ctx, 'hs_' + tag, exe, **dict(base, **kw))
        except subprocess.TimeoutExpired:
            raise Fail('%s: the first step did not end' % tag)
    def off(a, b):
        return max(step_off(a[1], b[1])[:2])
    def cut(b, n):
        """the dump b with its first n particles only"""
        head = struct.unpack_from('<i', b, 0)[0] + 8
        return b[:4] + struct.pack('<i', n) + b[8:head + n * (struct.calcsize(PART_FMT) + 8)] + struct.pack('<3i', 4, n, 4)
    def stops(tag, exe, b, **kw):
        """there is nothing to find: the run must stop with the message that says so"""
        d = ctx.dir('hs_' + tag)
        open(os.path.join(d, 'restartrad.sph'), 'wb').write(b)
        try:
            p, _ = run(exe, d, np=1, **dict(base, tf='0.012d0', dtout=-1, **kw))
        except subprocess.TimeoutExpired:
            raise Fail('%s: the run did not stop' % tag)
        if p.returncode == 0 or 'no smoothing length found for particle' not in p.stdout:
            raise Fail('%s: the run did not stop with the message that says why (return code %d)\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-600:]))
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        device = not exe.endswith('_cpu_sph')
        first = step(tag + '_first', exe)[0]
        right, worst, single = None, 0.0, 0.0
        for name, how, floor in (('right', {}, None), ('large', {0: 30.0}, None), ('huge', {0: 1e5}, None), ('all large', dict.fromkeys(range(50), 30.0), None), ('small', {0: 1e-5}, None), ('tiny', {0: 1e-12}, None),
                                 ('both', {0: 30.0, 1: 1e-5, 2: 12.3, 3: 0.03}, None), ('floor of some', {}, '0.022d0'), ('floor of all', {}, '0.05d0')):
            kw = dict(tf='0.012d0', files={'restartrad.sph': with_h(first, lambda k, h: h * how.get(k % 50, 1.0))}, **(dict(hfloor=floor) if floor else {}))
            a = step('%s_%s' % (tag, name.replace(' ', '_')), exe, **kw)
            if floor:
                right = step('%s_%s_again' % (tag, name.replace(' ', '_')), exe, **dict(kw, files={'restartrad.sph': with_h(first, lambda k, h: a[1][k][4])}))
            right = right or a
            worst = max(worst, off(right, a))
            if worst > 1e-6:
                raise Fail('%s, %s: h or rho differs by %.1e from those found from the right guesses (limit 1e-6)' % (tag, name, worst))
            if device:
                if step('%s_%s_1' % (tag, name.replace(' ', '_')), exe, ngpusph=1, **kw)[0] != a[0]:
                    raise Fail('%s: the GPU does not give the bytes of the CPUs' % name)
                single = max(single, off(a, step('%s_%s_7' % (tag, name.replace(' ', '_')), exe, ngpusph=7, ngpusphprec=2, **kw)))
                if single > 1e-5:
                    raise Fail('%s, single precision: h or rho differs by %.1e (limit 1e-5)' % (name, single))
        # (h of 0: without gravity, since the direct sum on the GPU, which starts before the search, stops at an h of 0 by itself)
        for name, b, kw in (('h_of_0', with_h(first, lambda k, h: 0.0 if k == 7 else h), dict(ngr=0)), ('20_particles', cut(first, 20), {})):
            stops('%s_%s' % (tag, name), exe, b, **kw)
            if device:
                stops('%s_%s_1' % (tag, name), exe, b, ngpusph=1, **kw)
                stops('%s_%s_7' % (tag, name), exe, b, ngpusph=7, ngpusphprec=2, **kw)
        out.append('%s: h and rho within %.1e of those found from the right guesses' % (tag, worst) + (', the GPU gives the bytes of the CPUs, single precision within %.1e' % single if device else ''))
    return 'the first step ends whatever the guesses; ' + '; '.join(out) + '; with nothing to find the run stops and says so'

def t_gpu_many(ctx):
    """The particles with more than 128 candidates are solved on the GPU by 32 threads together, with the bits that the CPUs give.

    Two snapshots with many such particles are made from a polytrope: some particles far from the star, whose spheres reach a good part of it, and three regions drawn together.  From each of them a
    few tens of steps are made with the smoothing lengths on the GPU (ngpusph=1), with the forces too (3), with the Verlet lists (7, two margins), with block steps and with two devices (SPHGPU_NDEV), and again with
    SPHGPU_NOMANY=1, which leaves those particles to the CPUs: the energies and the dumps must have the same bytes.  So must they with ngpusph=7 when only some of the lists find room, or none
    (SPHGPU_MANYROOM), when the candidates with the usual margin of the search are too many (SPHGPU_MANYCAP), with the pair kernels of the other kind of GPU (SPHGPU_FASTDP), with the forces not
    queued in advance (SPHGPU_NOAHEAD) and with single precision for the pairs against itself.
    Which lists find no room can change from run to run: with one search of the tree for each particle (hgroup=0) and little room the bytes must be the same too.
    log0.sph counts the particles: with SPHGPU_NOMANY=1 all are left to the CPUs, without it none, or only those with more than 2048 candidates (4096 in single precision).  With block steps the CPUs find the
    neighbours of all the particles, and only the sums of the forces with many terms are at stake.  With the sums in single precision (ngpusphprec=2) the CPUs, which work in double precision, do not give the same
    bits: the run that leaves particles to them (SPHGPU_NOMANY=1) must make the same steps with the same energies to 2e-6, and so must the one with the small margin (SPHGPU_MANYCAP).  So lists that find no room are not left to them there: the room grows and the call is
    made again.  The dumps must have the same bytes when the room is small at the start (SPHGPU_MANYROOM), and a star with 140 neighbours for each particle, more than there is room for, must give the same bytes in every
    run: also with one thread, with the particles copied to the CPUs at every step (SPHGPU_NOKEEP) and when a solve in the middle of the run finds no room (SPHGPU_NOROOM).
    A third snapshot has particles so far from the star that they have more than 4096 candidates.  In single precision 256 threads solve them, none is left to the CPUs after the first step, and the dumps are the same bytes with one
    thread, with a small room, with small chunks, with SPHGPU_NOKEEP, with SPHGPU_NOOWNEARLY and when a solve is made again (SPHGPU_NOROOM); when the CPUs solve them (SPHGPU_NOHUGE=1) the run makes the same steps with the same energies to 2e-6 (2e-5 with the fast settings).  The
    256 threads solve all those with more than 200 candidates too (SPHGPU_HUGE), and give the energies of the 32 threads to 2e-6.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf='0.1d0', dtout='0.05d0', hnewton='0.d0')
    names_env = ('SPHGPU_NOMANY', 'SPHGPU_MANYROOM', 'SPHGPU_MANYCAP', 'SPHGPU_FASTDP', 'SPHGPU_NOAHEAD', 'SPHGPU_NDEV', 'SPHGPU_NOROOM', 'SPHGPU_NOKEEP', 'SPHGPU_NOHUGE', 'SPHGPU_HUGE', 'SPHGPU_CHUNK', 'SPHGPU_NOOWNEARLY',
                 'SPHGPU_LISTMAX')
    saved = {k: os.environ.get(k) for k in names_env}
    def go(tag, start=None, env={}, threads=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gm_%s' % tag)
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start)
        p, e = run(ctx.exe, d, np=1, threads=threads, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
        m, q = re.search(r'more than 128 candidates: (\d+); particles left to the CPUs: (\d+)', log), re.search(r'solved by k_huge: (\d+)', log)
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], (int(m.group(1)), int(m.group(2))) if m else None, (p.stdout + p.stderr).count('the neighbour lists did not fit'), int(q.group(1)) if q else 0
    def apart(a, b):
        # how far the smoothing lengths and the densities of two dumps are from each other, at most: those of the particles outside the star, and all
        def state(data):
            n, step, at = struct.unpack_from('<i', data, 4)[0], struct.calcsize(PART_FMT) + 8, struct.unpack_from('<i', data, 0)[0] + 12
            return [struct.unpack_from('<6d', data, at + k * step) for k in range(n)]
        d = [(p[0] ** 2 + p[1] ** 2 + p[2] ** 2 > 1.0, max(abs(p[4] - q[4]) / p[4], abs(p[5] - q[5]) / p[5])) for p, q in zip(state(a), state(b))]
        return max([e for out, e in d if out] or [0.0]), max(e for out, e in d)
    out = []
    try:
        first, margin = go('start')[1][0][1], False
        for name, start in (('far', moved(first, far_points)), ('clumps', moved(first, clumped))):
            for mode, kw, env in (('1', dict(ngpusph=1), {}), ('3', dict(ngpusph=3), {}), ('7', dict(ngpusph=7), {}), ('7v', dict(ngpusph=7, ngpusphskin='0.05d0'), {}), ('block', dict(ngpusph=3, nblock=1), {}),
                                  ('ndev2', dict(ngpusph=7), {'SPHGPU_NDEV': '2'}), ('prec', dict(ngpusph=7, ngpusphprec=1), {}),
                                  ('ungrouped', dict(ngpusph=7, hgroup=0), {'SPHGPU_MANYROOM': '40'})):
                a = go('%s_%s_off' % (name, mode), start, dict(env, SPHGPU_NOMANY='1'), **kw)
                if len(a[0]) < (2 if mode == 'block' else 8):      # (with block steps a row is a whole cycle of them)
                    raise Fail('%s, %s: only %d rows of energies' % (name, mode, len(a[0])))
                more = (('some', {'SPHGPU_MANYROOM': '40'}), ('none', {'SPHGPU_MANYROOM': '0'}), ('margin', {'SPHGPU_MANYCAP': '130'}), ('dp0', {'SPHGPU_FASTDP': '0'}), ('dp1', {'SPHGPU_FASTDP': '1'}),
                        ('dp1some', {'SPHGPU_FASTDP': '1', 'SPHGPU_MANYROOM': '40'}), ('noahead', {'SPHGPU_NOAHEAD': '1'})) if mode == '7' else ()
                if a[2] is None or a[2][0] != 0 or (a[2][1] == 0) != (mode == 'block'):      # (with block steps the CPUs make the lists of all the particles)
                    raise Fail('%s, %s: SPHGPU_NOMANY=1 did not leave the particles to the CPUs (%s)' % (name, mode, a[2]))
                for sub, e2 in (('', {}),) + more:
                    b = go('%s_%s%s' % (name, mode, '_' + sub if sub else ''), start, dict(env, **e2), **kw)
                    if a[0] != b[0] or a[1] != b[1]:
                        raise Fail('%s, %s %s: the energies or a dump are not those of the run whose particles with many candidates the CPUs solve' % (name, mode, sub))
                    if b[2] is None or (mode != 'block' and (b[2][0] == 0 or (b[2][1] >= b[2][0]) != (sub == 'none'))):
                        raise Fail('%s, %s %s: %s particles with more than 128 candidates and left to the CPUs' % (name, mode, sub, b[2]))
                    if not sub:
                        out.append('%s %s: %d in %d rows, %d of them left' % (name, mode, b[2][0], len(b[0]), b[2][1]))
            single = dict(ngpusph=7, ngpusphprec=2, nvpred=1, cn1='0.3d0', cn3='0.1d0', nfew=0)
            a, b = go('%s_single' % name, start, **single), go('%s_single_nomany' % name, start, {'SPHGPU_NOMANY': '1'}, **single)
            off = max(abs(x[4] - y[4]) for x, y in zip(a[0], b[0])) / abs(a[0][0][4])
            if abs(len(a[0]) - len(b[0])) > 1 or off > 2e-6 or b[2] is None or b[2][1] == 0:
                raise Fail('%s, single precision, SPHGPU_NOMANY=1: %d rows instead of %d, the energies differ by %.1e, %s particles with many candidates and left to the CPUs' % (name, len(b[0]), len(a[0]), off, b[2]))
            out.append('%s in single precision: the same steps with %d particles left, energies within %.1e' % (name, b[2][1], off))
            b = go('%s_single_margin' % name, start, {'SPHGPU_MANYCAP': '130'}, **single)
            off = max(abs(x[4] - y[4]) for x, y in zip(a[0], b[0])) / abs(a[0][0][4])
            if abs(len(a[0]) - len(b[0])) > 1 or off > 2e-6 or b[2] is None or b[2][0] == 0 or b[2][1] > a[2][1]:
                raise Fail('%s, single precision, the small margin: %d rows instead of %d, the energies differ by %.1e, %s particles with many candidates and left to the CPUs (%s)'
                           % (name, len(b[0]), len(a[0]), off, b[2], a[2]))
            margin = margin or b[1] != a[1]      # (the threads share the candidates out in another way: the last bits of some sums are others)
            for room in ('40', '1'):
                b = go('%s_single_%s' % (name, room), start, {'SPHGPU_MANYROOM': room}, **single)
                if b[3] == 0 or a[1] != b[1] or a[2] != b[2]:
                    raise Fail('%s, single precision, room for %s neighbours at the start: it grew %d times, the dumps are %s, %s particles with many candidates and left to the CPUs (%s)'
                               % (name, room, b[3], 'the same' if a[1] == b[1] else 'others', b[2], a[2]))
        if not margin:
            raise Fail('single precision: SPHGPU_MANYCAP=130 changed no bit, so the search with the small margin was not made')
        fast = dict(ngravtree=2, ngravdevtree=1, ngravorder=4, treeacc='0.6d0', nvpred=3, cn3='0.3d0', hnewton='3d-4', ngravrebuild=-1, ngravbal=1)
        for name, start, forced, kw in (('lost', moved(first, lost_points), {}, {}), ('lost fast', moved(first, lost_points), {}, fast), ('far fast', moved(first, far_points), {'SPHGPU_HUGE': '200'}, fast),
                                        ('clumps', moved(first, clumped), {'SPHGPU_HUGE': '200'}, {})):
            tag, kw, a = 'huge_' + name.replace(' ', '_'), dict(kw, ngpusph=7, ngpusphprec=2), None
            for sub, threads, env in (('', 4, {}), ('one thread', 1, {}), ('small room', 4, {'SPHGPU_MANYROOM': '40'}), ('small chunks', 4, {'SPHGPU_CHUNK': '1024'}), ('copied', 4, {'SPHGPU_NOKEEP': '1'}),
                                      ('div v later', 4, {'SPHGPU_NOOWNEARLY': '1'}), ('made again', 4, {'SPHGPU_NOROOM': '9'})):
                b = go('%s_%s' % (tag, sub.replace(' ', '_')), start, dict(env, **forced), threads, **kw)
                a = a or b
                if b[1] != a[1] or b[4] == 0 or b[4] != a[4] or b[2] is None or b[2] != a[2]:
                    raise Fail('%s, %s: the dumps are %s, %d particles solved by the 256 threads (%d in the first run), %s with many candidates and left to the CPUs'
                               % (name, sub, 'the same' if a[1] == b[1] else 'others', b[4], a[4], b[2]))
            # against the 32 threads (forced) or the CPUs.  (Places that differ in the last digits make another tree of the gravity when it is built again, as the fast settings do in the middle of
            # the run: the energies then differ by a few 1e-6)
            b, limit = go(tag + '_without', start, {'SPHGPU_NOHUGE': '1'}, 4, **kw), 2e-5 if name == 'lost fast' else 2e-6
            off = max(abs(x[4] - y[4]) for x, y in zip(a[0], b[0])) / abs(a[0][0][4])
            # (in the first step the smoothing length of a particle that was moved is that of the place it comes from, too far from the new one for the solve: the CPUs make it then, with these
            # threads or without them)
            if abs(len(a[0]) - len(b[0])) > 1 or off > limit or b[4] != 0 or b[2] is None or (b[2][1] != a[2][1] if forced else a[2][1] > 10 or b[2][1] <= a[2][1]):
                raise Fail('%s, SPHGPU_NOHUGE=1: %d rows instead of %d, the energies differ by %.1e, %s particles with many candidates and left to the CPUs (%s with the 256 threads), %d solved by the 256 threads'
                           % (name, len(b[0]), len(a[0]), off, b[2], a[2], b[4]))
            # (a particle far from the star has next to no energy: its smoothing length and its density must be right too.  The others, solved in single precision from places with other last digits,
            # are found to the tolerance of the solve)
            far, near = apart(a[1][-1][1], b[1][-1][1])
            if far > 1e-7 or near > 1e-4:
                raise Fail('%s, SPHGPU_NOHUGE=1: the smoothing lengths and the densities differ by %.1e outside the star and by %.1e in all' % (name, far, near))
            out.append('%s: %d solved by 256 threads in %d rows, the same %d dumps in every run, energies within %.1e, h and rho within %.1e of those without them (%.1e outside the star)'
                       % (name, a[4], len(a[0]), len(a[1]), off, near, far))
            if not forced:
                # there is no more room for the lists than at the start: the CPUs make those particles from the first of them on, as with SPHGPU_NOHUGE=1
                c = go(tag + '_no_room', start, {'SPHGPU_MANYROOM': '40', 'SPHGPU_LISTMAX': '40'}, 4, **kw)
                if c[4] != 0 or c[2] != b[2] or c[0] != b[0] or c[1] != b[1]:
                    raise Fail('%s, no room for the lists: %d solved by the 256 threads, %s left to the CPUs (%s with SPHGPU_NOHUGE=1), the energies are %s, the dumps are %s'
                               % (name, c[4], c[2], b[2], 'the same' if c[0] == b[0] else 'others', 'the same' if c[1] == b[1] else 'others'))
        crowd = dict(ngpusph=7, ngpusphprec=2, ngravtree=2, nnopt=100, nkernel=2, n=4000, tf='0.3d0', dtout='0.05d0')
        for name, kw in (('crowd', {}), ('crowd fast', dict(ngravdevtree=1, ngravorder=4, treeacc='0.6d0', nvpred=3, cn3='0.3d0', hnewton='3d-4', ngravrebuild=-1, ngravbal=1))):
            tag, a = name.replace(' ', '_'), None
            for sub, threads, env, more in (('', 4, {}, 0), ('one thread', 1, {}, 0), ('small room', 4, {'SPHGPU_MANYROOM': '40'}, 0), ('no room in the 9th solve', 4, {'SPHGPU_NOROOM': '9'}, 1), ('copied', 4, {'SPHGPU_NOKEEP': '1'}, 0)):
                b = go('%s_%s' % (tag, sub.replace(' ', '_')), None, env, threads, **dict(crowd, **kw))
                a = a or b
                if b[3] < 1 + more or b[1] != a[1] or b[2] is None or b[2][1] != 0:
                    raise Fail('%s, %s: the room for the lists grew %d times, the dumps are %s, %s particles left to the CPUs' % (name, sub, b[3], 'the same' if a[1] == b[1] else 'others', b[2]))
            out.append('%s: the same %d dumps in every run, the room grew' % (name, len(a[1])))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the GPU gives the bits of the CPUs for the particles with more than 128 candidates: ' + '; '.join(out)

def t_gpu_forces(ctx):
    """ngpusph=3 (the pair sums of the forces on the GPU too) agrees with ngpusph=1, to the rounding of the sums.

    Bit 2 of ngpusph puts div v, curl v, the accelerations and du/dt on the GPU, with the terms and the order of
    the sums of the CPU; they can differ from the CPU's in the last bit of a term (sqrt against pow in the
    viscosity).  An unrelaxed polytrope, whose particles approach each other and several time-step bins, is run
    with shared and with block steps: the energies of every row must agree with ngpusph=1 to one unit of the last
    digit that energy0.sph prints (7 digits: a rounding of a sum can change that digit, and 1e-9 asked for the
    same digits), and a run
    with ngpusphcheck=2 (the CPUs make the sums too and the differences go to log0.sph) must report
    differences of the accelerations below 1e-12 of the particle's and of du/dt below 1e-10 of the largest.
    The CPU build says that it has no GPU code and gives the same bits.  With the entropy as the variable (nintvar=1) the CPUs
    multiply du/dt by a power of the density: the dump of every step of a wide star must have the same bytes with 1, 5 and 7 threads.
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        for np_ in (1, ctx.np):
            for blk in (0, 1):
                res, txt = {}, {}
                for mode, extra in (('1', dict(ngpusph=1)), ('3', dict(ngpusph=3)), ('3c', dict(ngpusph=3, ngpusphcheck=2))):
                    d = ctx.dir('gf_%s_%d_%d_%s' % (tag, np_, blk, mode))
                    p, e = run(exe, d, np=np_, **dict(POLY, nrelax=0, nblock=blk, tf=1, dtout=0.5, **extra))
                    log = open(os.path.join(d, 'log0.sph')).read() if os.path.exists(os.path.join(d, 'log0.sph')) else ''
                    if mode != '1':
                        want = ('ngpusph: the pair sums (forces) on the CPUs: this build has no GPU code' if tag == 'cpu'
                                else 'ngpusph: the pair sums (forces) on the GPU')
                        if want not in log:
                            raise Fail('%s build, np=%d, nblock=%d, ngpusph mode %s: log0.sph does not say "%s"\n%s'
                                       % (tag, np_, blk, mode, want, (p.stdout + p.stderr)[-600:]))
                    res[mode] = energies(e)
                    txt[mode] = energy_words(e)
                    if mode == '3c' and tag == 'gpu':
                        lines = [l for l in log.splitlines() if l.startswith(' ngpusphcheck forces:') or l.startswith('ngpusphcheck forces:')]
                        if not lines:
                            raise Fail('np=%d, nblock=%d: ngpusphcheck=2 wrote no line of differences' % (np_, blk))
                        worst = 0.0
                        worstdu = 0.0
                        for l in lines:
                            f = l.split()
                            a = float(f[f.index('a_rel_max') + 1])
                            du = float(f[f.index('du_max') + 1]) / max(float(f[f.index('du_ref') + 1]), 1e-300)
                            worst, worstdu = max(worst, a), max(worstdu, du)
                        if worst > 1e-12 or worstdu > 1e-10:
                            raise Fail('np=%d, nblock=%d: the forces on the GPU differ from the CPU by %.2e of a (limit 1e-12) '
                                       'and %.2e of du/dt (limit 1e-10)' % (np_, blk, worst, worstdu))
                for mode in ('3', '3c'):
                    if len(res['1']) != len(res[mode]):
                        raise Fail('%s build, np=%d, nblock=%d: ngpusph mode %s gives another number of rows' % (tag, np_, blk, mode))
                    for r1, r3, w1, w3 in zip(res['1'], res[mode], txt['1'], txt[mode]):
                        for k, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
                            if tag == 'cpu':
                                if r1[k] != r3[k]:
                                    raise Fail('%s build, np=%d, nblock=%d: ngpusph mode %s changes %s' % (tag, np_, blk, mode, name))
                            else:
                                close_digits(w3[k], w1[k], 1, '%s, np=%d, nblock=%d, ngpusph=%s against 1' % (name, np_, blk, mode))
                out.append('%s np=%d nblock=%d: %d rows' % (tag, np_, blk, len(res['1'])))
    if ctx.exe:
        one = None
        for th in (1, 5, 7):
            d = ctx.dir('gf_entropy_%d' % th)
            run(ctx.exe, d, np=1, threads=th, **dict(POLY, n=3001, starradius='1.2d0', nrelax=0, nintvar=1, ngpusph=3, tf='3d0', dtout=-1))
            dumps = [open(f, 'rb').read() for f in sorted(glob.glob(os.path.join(d, 'out*.sph')))]
            one = one or dumps
            if len(dumps) < 20 or dumps != one:
                raise Fail('nintvar=1 with %d threads: %d dumps instead of %d, %d of them with other bytes' % (th, len(dumps), len(one), sum(u != v for u, v in zip(dumps, one))))
        out.append('nintvar=1: the same bytes of %d dumps with 1, 5 and 7 threads' % len(one))
    return 'ngpusph=3 agrees with 1 (and the check of the forces is clean): ' + '; '.join(out)

def t_gpu_ranks(ctx):
    """ngpusphcheck=2 and 3 with more ranks than GPUs: a rank without a GPU of its own takes part in the comparison (it left the run hanging).

    With ngpuperrank=1 rank r uses GPU r, and a rank beyond the GPUs of the node does the SPH on the CPUs.  The comparison of the forces
    (ngpusphcheck=2) adds the sums of all the ranks with collective calls, which such a rank used to skip.  CUDA_VISIBLE_DEVICES=0 shows one GPU only, so
    with 2 or 3 ranks one or two of them have none, on any node.  An unrelaxed polytrope is run with ngpusph=3 and ngpusphcheck=2 and 3 (and with
    ngpusph=1): it must finish within 5 minutes, write the lines of the comparison and give the energies of ngpusph=1 to 1e-9 (the check goes on with the
    forces of the CPUs).  The CPU build has no GPUs and is not run.
    """
    if not ctx.exe:
        return 'no GPU executable'
    out = []
    old = os.environ.get('CUDA_VISIBLE_DEVICES')
    os.environ['CUDA_VISIBLE_DEVICES'] = '0'
    try:
        for np_ in (2, 3):
            res = {}
            for mode, extra in (('1', dict(ngpusph=1)), ('3c', dict(ngpusph=3, ngpusphcheck=2)), ('3cc', dict(ngpusph=3, ngpusphcheck=3))):
                d = ctx.dir('gk_%d_%s' % (np_, mode))
                try:
                    p, e = run(ctx.exe, d, np=np_, timeout=300, **dict(POLY, nrelax=0, nblock=0, tf=1, dtout=0.5, **extra))
                except subprocess.TimeoutExpired:
                    raise Fail('np=%d, ngpusph mode %s: no end after 5 minutes (a rank waits for the others)' % (np_, mode))
                res[mode] = energies(e)
                if mode != '1':
                    log = open(os.path.join(d, 'log0.sph')).read()
                    lines = [l for l in log.splitlines() if 'ngpusphcheck forces:' in l]
                    if not lines:
                        raise Fail('np=%d, ngpusph mode %s: no line of differences in log0.sph\n%s' % (np_, mode, (p.stdout + p.stderr)[-600:]))
                    for l in lines:
                        f = l.split()
                        if float(f[f.index('a_rel_max') + 1]) > 1e-12:
                            raise Fail('np=%d, ngpusph mode %s: the forces on the GPU differ from the CPU: %s' % (np_, mode, l.strip()))
            for mode in ('3c', '3cc'):
                if len(res['1']) != len(res[mode]):
                    raise Fail('np=%d, ngpusph mode %s gives another number of rows' % (np_, mode))
                for r1, r3 in zip(res['1'], res[mode]):
                    for k, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
                        close(r3[k], r1[k], 1e-9, '%s, np=%d, ngpusph mode %s against 1' % (name, np_, mode))
            out.append('np=%d: %d rows' % (np_, len(res['1'])))
    finally:
        if old is None:
            os.environ.pop('CUDA_VISIBLE_DEVICES', None)
        else:
            os.environ['CUDA_VISIBLE_DEVICES'] = old
    return 'ngpusphcheck with ranks that have no GPU of their own finishes and agrees with ngpusph=1: ' + '; '.join(out)

def t_gpu_resident(ctx):
    """ngpusph=7 (the candidates of the smoothing-length search kept on the GPU between steps: Verlet lists) gives exactly the bits of ngpusph=3.

    An unrelaxed polytrope, whose particles move, is run with the margin of the lists made small (ngpusphskin=0.05) so that they are built again several times in the run.
    The energies of every row and the bytes of every dump must be those of ngpusph=3, on one rank and on several; and with ngpusphcheck=3 (the GPU against the CPU at every
    step: the smoothing lengths, the lists and the forces, going on with the CPU forces) those of ngpusph=3 with ngpusphcheck=3.  The CPU build says that it has no GPU code and gives the same bits.
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        for np_ in (1, ctx.np):
            res = {}
            for mode, extra in (('3', dict(ngpusph=3)), ('7', dict(ngpusph=7, ngpusphskin='0.05d0')), ('3c', dict(ngpusph=3, ngpusphcheck=3)),
                                ('7c', dict(ngpusph=7, ngpusphskin='0.05d0', ngpusphcheck=3))):
                d = ctx.dir('gr_%s_%d_%s' % (tag, np_, mode))
                p, e = run(exe, d, np=np_, **dict(POLY, nrelax=0, tf=1, dtout=1, **extra))
                names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
                if not names:
                    raise Fail('%s build, np=%d, ngpusph mode %s: no dump was written\n%s' % (tag, np_, mode, (p.stdout + p.stderr)[-800:]))
                log = open(os.path.join(d, 'log0.sph')).read() if os.path.exists(os.path.join(d, 'log0.sph')) else ''
                want = 'ngpusph: h, rho and neighbour lists on the CPUs: this build has no GPU code' if tag == 'cpu' else 'ngpusph: h, rho and neighbour lists on the GPU'
                if want not in log:
                    raise Fail('%s build, np=%d, ngpusph mode %s: log0.sph does not say "%s"' % (tag, np_, mode, want))
                res[mode] = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
            # (with ngpusphcheck the run goes on with the forces of the CPU, so the runs with the check are compared with each other)
            for mode, ref in (('7', '3'), ('7c', '3c')):
                if res[ref][0] != res[mode][0]:
                    raise Fail('%s build, np=%d: ngpusph mode %s changes the energies of mode %s' % (tag, np_, mode, ref))
                if res[ref][1] != res[mode][1]:
                    raise Fail('%s build, np=%d: ngpusph mode %s changes a dump of mode %s' % (tag, np_, mode, ref))
            out.append('%s np=%d: %d rows, %d dumps' % (tag, np_, len(res['3'][0]), len(res['3'][1])))
    return 'ngpusph=7 gives the bits of 3, also with the check against the CPU: ' + '; '.join(out)

def t_gpu_mixed(ctx):
    """ngpusphprec=1 and 2 (the forces on the GPU in single precision, and with 2 the smoothing lengths and the densities too) stay within the tolerances given below.

    An unrelaxed polytrope is run with ngpusph=3, ngpusphprec=1 and ngpusphcheck=2 (the CPUs make the forces too and the differences go to log0.sph; the run goes on with the CPU
    forces): the accelerations must differ by less than 1e-4 of the particle's and du/dt by less than 1e-3 of the largest, at every step.  The same run without the check must end with
    energies within 1e-4 of those of ngpusph=3 in double precision.  The CPU build says it has no GPU code and gives the same bits.

    With ngpusph=7 the particles after one step with ngpusphprec=1 and 2 are compared with those of double precision: h and rho must be within 2e-5, and the acceleration and du/dt within 1e-4 of the
    largest.  The cases: the polytrope, with a floor of the smoothing lengths, with nav=1, 2 and 3, with nintvar=1, with three times the neighbours; particles that see a good part of the star and
    regions drawn together (more than 128 candidates); and two stars 1e4 apart, whose coordinates have no digits left in single precision for the distance of two neighbours, as they are and with
    particles scattered around them (each of these is solved by itself, not with a group).

    With nnopt=13 most particles of the lattice have their 12 neighbours just at 1.5h, where the sum that the correction for the smoothing length divides by is nearly zero.  The energy of such a star
    changes by 0.09 in double precision; with ngpusphprec=1 it must not change by more than 0.2 (by more than 1 if the correction were not left out there: OM0_LEAST).
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        for np_ in (1, ctx.np):
            res = {}
            for mode, extra in (('d', dict(ngpusph=3)), ('m', dict(ngpusph=3, ngpusphprec=1)), ('mc', dict(ngpusph=3, ngpusphprec=1, ngpusphcheck=2))):
                d = ctx.dir('gm_%s_%d_%s' % (tag, np_, mode))
                p, e = run(exe, d, np=np_, **dict(POLY, nrelax=0, tf=1, dtout=1, **extra))
                log = open(os.path.join(d, 'log0.sph')).read() if os.path.exists(os.path.join(d, 'log0.sph')) else ''
                res[mode] = energies(e)
                if mode == 'mc' and tag == 'gpu':
                    lines = [l for l in log.splitlines() if 'ngpusphcheck forces:' in l]
                    if not lines:
                        raise Fail('np=%d: ngpusphcheck=2 wrote no line of differences' % np_)
                    worst = worstdu = 0.0
                    for l in lines:
                        f = l.split('forces:')[1].split()
                        worst = max(worst, float(f[f.index('a_rel_max') + 1]))
                        worstdu = max(worstdu, float(f[f.index('du_max') + 1]) / max(float(f[f.index('du_ref') + 1]), 1e-300))
                    if worst > 1e-4 or worstdu > 1e-3:
                        raise Fail('np=%d: single precision differs from the CPU by %.2e of a (limit 1e-4) and %.2e of du/dt (limit 1e-3)' % (np_, worst, worstdu))
                    out.append('np=%d: a %.1e, du/dt %.1e' % (np_, worst, worstdu))
            tol = 0.0 if tag == 'cpu' else 1e-4
            if len(res['d']) != len(res['m']):
                raise Fail('%s build, np=%d: another number of rows' % (tag, np_))
            for r1, r2 in zip(res['d'], res['m']):
                for k, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
                    if tol == 0.0:
                        if r1[k] != r2[k]:
                            raise Fail('%s build, np=%d: ngpusphprec=1 changes %s' % (tag, np_, name))
                    else:
                        close(r2[k], r1[k], tol, '%s, np=%d, ngpusphprec=1 against 0' % (name, np_))
    if ctx.exe:
        base = dict(POLY, n=4000, nrelax=0, ngpusph=7, ngravtree=2, tf='0.005d0')
        first = one_step(ctx, 'gm_first', ctx.exe, **base)[0]
        far = dict(init="'hyp'", startfile1="'star.sph'", startfile2="'star.sph'", sep0='1d4', e0='1d0', rp='0.3d0')
        spread, clumps = [{'restartrad.sph': moved(first, how)} for how in (far_points, clumped)]
        for tag, files, kw in (('plain', {}, {}), ('floor', {}, dict(hfloor='4d-3')), ('nav1', {}, dict(nav=1)), ('nav2', {}, dict(nav=2)), ('nav3', {}, dict(nav=3)), ('nintvar1', {}, dict(nintvar=1)),
                               ('dense', {}, dict(nnopt=60)), ('spread', spread, dict(tf='0.012d0')), ('clumps', clumps, dict(tf='0.012d0')),
                               ('far', {'star.sph': first}, far), ('far spread', {'star.sph': moved(first, far_points)}, far)):
            x = one_step(ctx, 'gm_%s_0' % tag.replace(' ', '_'), ctx.exe, files=files, **dict(base, **kw))
            for prec in (1, 2):
                y = one_step(ctx, 'gm_%s_%d' % (tag.replace(' ', '_'), prec), ctx.exe, files=files, **dict(base, ngpusphprec=prec, **kw))
                off = step_off(x[1], y[1])
                if x[0] == y[0] or len(x[1]) != len(y[1]) or max(off[:2]) > 2e-5 or max(off[2:]) > 1e-4:
                    raise Fail('%s, one step with ngpusphprec=%d: h and rho differ by %.1e and %.1e (limit 2e-5), the acceleration and du/dt by %.1e and %.1e (limit 1e-4; not 0 all of them)' % ((tag, prec) + tuple(off)))
                out.append('%s, ngpusphprec=%d: %.0e %.0e %.0e %.0e' % ((tag, prec) + tuple(off)))
        p, e = run(ctx.exe, ctx.dir('gm_few'), np=1, **dict(POLY, n=2000, nnopt=13, nrelax=0, ngpusph=7, ngravtree=2, ngpusphprec=1, tf=1, dtout=1))
        rows = energies(e) if p.returncode == 0 else []
        change = max(abs(r[4] / rows[0][4] - 1) for r in rows) if len(rows) > 1 else 9e99
        if not change < 0.2:
            raise Fail('nnopt=13, ngpusphprec=1: return code %d, the energy changes by %.1e (limit 0.2)' % (p.returncode, change))
        out.append('nnopt=13: the energy to %.0e' % change)
    return 'single precision within the tolerances' + (': ' + '; '.join(out) if out else ' (CPU build: the same bits)')

def t_sph_auto(ctx):
    """ngpusph=-1 chooses from the configuration, says so in log0.sph, and gives exactly the bits of the value it chose, set by hand.

    The line "SPH on the GPU: ngpusph=-1 (auto): <why> -> ngpusph=N" must be in log0.sph; the energies of every row and the bytes of every dump must be those of a run with ngpusph=N.  The CPU build must
    choose 0.  With a GPU build and a tree on the GPU or on the CPUs the choice is 7; with the direct sum it depends on the threads per rank, the particles (a star below and one above each limit) and the ranks
    (several ranks: 1).  With the direct sum on one GPU and 32 threads or more the limits depend on the class of the GPU (ngpuclass: 1 mid, 2 strong, -1 from the GPU): the cases write the class, each limit has a star below
    and one above for both classes, and with ngpuclass=-1 the line of log0.sph must say a class that agrees with the number of multiprocessors it says it read.
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        cpu = exe.endswith('_cpu_sph')
        if cpu:
            for np_ in (1, ctx.np):
                for gname, gx in (('direct', dict(ngravtree=0)), ('tree', dict(ngravtree=1, treeacc='0.5d0'))):
                    chosen = auto_case(ctx, exe, 'sa_cpu_%d_%s' % (np_, gname), np_, 1, 5000, gx, (None, 0))
                    out.append('cpu np=%d %s -> %d' % (np_, gname, chosen[1]))
            continue
        ngpu = gpus_visible()
        for label, np_, threads, nn, written, want in AUTO_CASES_SPH:
            if written.get('ngpuperrank', 1) > max(ngpu, 1):
                out.append('%s skipped (needs %d GPUs, %d here)' % (label, written['ngpuperrank'], ngpu))
                continue
            chosen = auto_case(ctx, exe, 'sa_' + label, np_, threads, nn, written, (None, want))
            if chosen is None:
                out.append('%s skipped (no OpenMP)' % label)
                continue
            out.append('%s -> %d' % (label, chosen[1]))
        # ngpuclass=-1 (the default): the class is read from the number of multiprocessors of the GPU; the line of log0.sph says both, and the choice must be the one of that class (a star at which the two classes differ:
        # 63 threads 68000 particles, 7 for the strong class and 0 for the mid one; 32 threads 83000 particles, 0 for the mid one and 7 for the strong one)
        for label, threads, nn, want_mid, want_strong in (('class_read_63t', 63, 68000, 0, 7), ('class_read_32t', 32, 83000, 0, 7)):
            chosen = auto_case(ctx, exe, 'sa_' + label, 1, threads, nn, dict(ngravtree=0), (None, None))
            if chosen is None:
                out.append('%s skipped (no OpenMP)' % label)
                continue
            text = open(os.path.join(ctx.base, 'au_sa_%s_auto' % label, 'log0.sph')).read()      # (ctx.dir would empty the folder)
            m = re.search(r'on one GPU of class (mid|strong) \((?:(\d+) SMs|SMs not known)\)', text)
            if not m:
                raise Fail('%s: the line of log0.sph does not say the class of the GPU and the number of multiprocessors\n%s'
                           % (label, '\n'.join(l for l in text.split('\n') if 'ngpusph=-1' in l)))
            sm = int(m.group(2)) if m.group(2) else 0
            cls = 'mid' if 1 <= sm < 100 else 'strong'
            if m.group(1) != cls:
                raise Fail('%s: the log says class %s for %d multiprocessors, which is %s' % (label, m.group(1), sm, cls))
            want = want_mid if cls == 'mid' else want_strong
            if chosen[1] != want:
                raise Fail('%s: class %s (%d SMs) and %d threads, N=%d: chose ngpusph=%d, the rule says %d' % (label, cls, sm, threads, nn, chosen[1], want))
            out.append('%s -> %d (%s, %d SMs)' % (label, chosen[1], cls, sm))
        # a class that is not -1, 1 or 2 stops the run with a message
        d = ctx.dir('sa_class_bad')
        p, _ = run(exe, d, np=1, ngravtree=0, ngpuclass=3, **dict(POLY, n=2000, tf=0.1, dtout=1))
        if 'ngpuclass must be -1, 1 or 2' not in p.stdout + p.stderr:
            raise Fail('ngpuclass=3 was not refused with a message\n' + (p.stdout + p.stderr)[-600:])
        out.append('ngpuclass=3 refused')
    return 'ngpusph=-1 chooses as the rule says, says so, and gives the bits of its choice: ' + '; '.join(out)

def t_vdotsm(ctx):
    """With cn2 and cn4 finite (tstep uses the smoothed accelerations of vdotsm) ngpusph=1 gives the bits of 0 and ngpusph=7 those of 3.

    vdotsm sums the accelerations over the neighbour lists in list(), so whoever keeps the lists on the GPU (ngpusph=7) has to copy them when the courant numbers cn2 or cn4
    make tstep read the result; before, vdotsm read lists of an older step and the time step, and the run, came out wrong.  An unrelaxed polytrope (nrelax=0) is run with
    cn2=0.06 and cn4=0.1 and ngpusph 0, 1, 3 and 7: the energies of every row, the bytes of every dump and the number of steps of ngpusph=1 must be those of 0, and of 7 those of 3
    (the CPU build: all four the same).  The same run with cn2 and cn4 at their default (1d30) must come out different, or the test would prove nothing.
    """
    out = []
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        for np_ in (1, ctx.np):
            res = {}
            for mode, extra in (('0', dict(ngpusph=0)), ('1', dict(ngpusph=1)), ('3', dict(ngpusph=3)), ('7', dict(ngpusph=7)),
                                ('d', dict(ngpusph=7, cn2='1.d30', cn4='1.d30'))):
                d = ctx.dir('vd_%s_%d_%s' % (tag, np_, mode))
                p, e = run(exe, d, np=np_, **dict(POLY, nrelax=0, tf=1, dtout=1, **dict(dict(cn2='0.06d0', cn4='0.1d0'), **extra)))
                names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
                if not names:
                    raise Fail('%s build, np=%d, mode %s: no dump was written\n%s' % (tag, np_, mode, (p.stdout + p.stderr)[-800:]))
                steps = len(re.findall(r'^mainit', p.stdout, re.M))
                res[mode] = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names], steps)
            for mode, ref in (('1', '0'), ('7', '3')) + ((('3', '0'), ('7', '0')) if tag == 'cpu' else ()):
                for k, what in ((0, 'energies'), (1, 'a dump'), (2, 'the number of steps')):
                    if res[mode][k] != res[ref][k]:
                        raise Fail('%s build, np=%d: ngpusph=%s changes %s of ngpusph=%s (cn2=0.06, cn4=0.1, nrelax=0)' % (tag, np_, mode, what, ref))
            if res['7'][2] == res['d'][2] and res['7'][0] == res['d'][0]:
                raise Fail('%s build, np=%d: cn2=0.06 and cn4=0.1 do not change the run (%d steps): the test proves nothing' % (tag, np_, res['7'][2]))
            out.append('%s np=%d: %d steps (%d with the default cn2, cn4)' % (tag, np_, res['7'][2], res['d'][2]))
    return 'with cn2 and cn4 finite ngpusph=1 gives the bits of 0 and 7 those of 3: ' + '; '.join(out)

AUTOTUNE = os.path.join(ROOT, 'parallel_bleeding_edge', 'tools', 'sph_autotune.py')

def tree_sha(d):
    """sha256 of every file under d (but not under the autotune_* folders that the tool makes), by relative name."""
    res = {}
    for root, dirs, files in os.walk(d):
        dirs[:] = [x for x in dirs if not x.startswith('autotune_')]
        for n in sorted(files):
            p = os.path.join(root, n)
            h = hashlib.sha256()
            with open(p, 'rb') as f:
                for blk in iter(lambda: f.read(1 << 20), b''):
                    h.update(blk)
            res[os.path.relpath(p, d)] = h.hexdigest()
    return res

def procs_in(d):
    """The pids of the processes that run in d or below it (Linux); None where there is no /proc."""
    real = os.path.realpath(d)
    if not os.path.isdir('/proc/self'):
        return None
    out = []
    for p in os.listdir('/proc'):
        if p.isdigit():
            try:
                cwd = os.readlink('/proc/%s/cwd' % p)
            except OSError:
                continue
            if cwd == real or cwd.startswith(real + os.sep):
                out.append(int(p))
    return out

def autotune_advice_checks():
    """The advice of sph_autotune.py on candidates with step times that are written here (no run, so no time of this machine is asserted): the pair that sph.input gives now is advised when it
    is the fastest or equivalent to it (3%), before the pair of the automatic rule and before the fastest; the line "as it is now" is always there, with a time or with why it has none and
    never with a negative percentage; with one repetition a difference below 10% is said not to be sure, also when two pairs are advised and when one candidate was measured twice.
    Returns the number of cases."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('sph_autotune', AUTOTUNE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    def cands(rows):
        res = []
        for pair, v in rows:
            c = mod.Cand(*pair)
            if v is None:
                c.runs = [dict(status='died', ms=[], note='exit code 3')]
            else:
                c.runs = [dict(status='ok', ms=[x] * 30, note='') for x in (v if isinstance(v, list) else [v])]
            c.finish()
            res.append(c)
        return res

    # name, candidates ((ngravtree, ngpusph), step ms or the ms of each repetition, or None for a run that died), pair of the automatic rule, pair of the file now, ngravtree and ngpusph
    # written in the file, the pair advised, what the text must hold, what it must not
    cases = [
        ('the pair of the file is equivalent: kept before the automatic rule and the fastest', [((0, 0), 10.0), ((0, 7), 9.8)], (0, 7), (0, 0), 0, 0, (0, 0),
         [r'Nothing to change: your sph\.input as it is now \(ngravtree=0, ngpusph=0\) gives 10\.00 ms a step, within 2\.0% of the fastest'], ['The difference is']),
        ('not equivalent, the automatic rule is among the equivalent: that one', [((0, 0), 12.0), ((0, 7), 10.0), ((0, 1), 10.1)], (0, 1), (0, 0), 0, 0, (0, 1),
         [r'ngpusph = 1', r'Your sph\.input as it is now \(ngravtree=0, ngpusph=0\): 12\.00 ms a step; with the advised values 10\.10, 15\.8% less'], ['The difference is']),
        ('neither the file nor the automatic rule is equivalent: the fastest', [((0, 0), 12.0), ((0, 7), 10.0), ((0, 3), 10.1), ((0, 1), 11.5)], (0, 1), (0, 0), 0, 0, (0, 7),
         [r'Neither your sph\.input as it is now nor the automatic rule', r'ngpusph = 7'], ['The difference is']),
        ('one repetition, a gain below 10%: not sure', [((0, 0), 10.0), ((0, 7), 9.2)], (0, 7), (0, 0), 0, 0, (0, 7),
         [r'The difference is 8\.0%', r'--reps 3'], []),
        ('one repetition, a gain above 10%: sure enough', [((0, 0), 10.0), ((0, 7), 7.0)], (0, 7), (0, 0), 0, 0, (0, 7), [], ['The difference is']),
        ('one repetition, the nearest candidate that is not equivalent is below 10% behind', [((0, 0), 10.0), ((0, 7), 10.6)], (0, 0), (0, 0), 0, 0, (0, 0),
         [r'Nothing to change', r'The difference is 6\.0%'], []),
        ('three repetitions: no such line', [((0, 0), [10.0, 10.1, 9.9]), ((0, 7), [9.2, 9.3, 9.1])], (0, 7), (0, 0), 0, 0, (0, 7), [r'ngpusph = 7'], ['The difference is']),
        ('the file has -1 and the gravity of the file has an equivalent pair', [((0, 0), 9.9), ((0, 7), 10.0), ((2, 0), 11.0), ((2, 7), 9.5)], (2, 7), (0, 7), 0, -1, (2, 7),
         [r'To keep the same gravity nothing needs to change', r'which the code runs as ngravtree=0, ngpusph=7', r'The file has -1', r'ngpusph = 7', r'ngravtree = 2'], []),
        ('the pair of the file died: said, not silent', [((0, 0), 10.0), ((0, 7), 9.0), ((0, 3), None)], (0, 7), (0, 3), 0, 3, (0, 7),
         [r'Your sph\.input as it is now \(ngravtree=0, ngpusph=3\): not measured'], []),
        ('one repetition, two pairs advised and the fastest overall is below 10% ahead of the next (times of a real run)',
         [((0, 0), 14.95), ((0, 7), 23.10), ((2, 0), 13.86), ((2, 7), 14.39), ((0, 3), 23.35)], (2, 7), (0, 3), 0, 3, (2, 0),
         [r'To keep the same gravity write in sph\.input', r'To take the fastest and accept the other gravity solver',
          r'The difference between the fastest overall and the next candidate is 3\.8%'], []),
        ('one candidate was measured twice and the others once: a difference below 10% is still not sure', [((0, 0), [10.0, 10.2]), ((0, 7), 9.2)], (0, 7), (0, 0), 0, 0, (0, 7),
         [r'The difference is 8\.9%', r'--reps 3'], []),
    ]
    for name, rows, auto, cur, ug, us, want, present, absent in cases:
        cs = cands(rows)
        rec, best, eq = mod.advise(cs, auto, cur)
        text = '\n'.join(mod.advice_lines(cs, rec, best, eq, auto, cur, ug, us, 35))
        if rec is None or rec.pair != want:
            raise Fail('advice on fixed times, "%s": advised %s, expected %s\n%s' % (name, rec.pair if rec else None, want, text))
        for pat in present:
            if not re.search(pat, text):
                raise Fail('advice on fixed times, "%s": the text does not hold /%s/\n%s' % (name, pat, text))
        for pat in absent + [r'-\d+(\.\d+)?% less']:
            if re.search(pat, text):
                raise Fail('advice on fixed times, "%s": the text holds /%s/\n%s' % (name, pat, text))
        if not re.search(r'(?i)your sph\.input as it is now', text):
            raise Fail('advice on fixed times, "%s": no line about the pair of the file as it is now\n%s' % (name, text))
    return len(cases)

def autotune_measure_checks():
    """measure() of sph_autotune.py on runs with step times that are written here: a run with steady steps counts as it is; a run with some steps much slower than the others (the mean
    above 1.10 times the median) is done again, and then only the second counts when it is steady and both when it is not, or when the second did not end; a run that did not end is not
    done again.  With the times of a real case (a candidate that shared the machine for a while, 34.77 ms a step instead of 15) the candidate measured again is the one advised.  Returns
    the number of cases."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('sph_autotune', AUTOTUNE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    steady, tail, slow = [10.0] * 30, [10.0] * 27 + [17.0] * 3, [10.0] * 25 + [60.0] * 5        # mean over median: 1, 1.07 (the largest seen on a quiet machine), 1.83
    mild = [10.0] * 28 + [26.0, 27.0]                                                           # 1.11: a real run that shared the machine for a moment (16.20 ms a step instead of 14.4)
    ok = lambda ms: dict(status='ok', ms=list(ms), note='')
    died = lambda: dict(status='died', ms=[], note='exit code 3')
    # name, the runs in the order they are handed out, how many are done, which of them count, a word of the note of the last
    cases = [
        ('steady steps: one run', [ok(steady), ok(steady)], 1, [0], None),
        ('a mean 7% above the median is steady', [ok(tail), ok(steady)], 1, [0], None),
        ('a mean 11% above the median is not: the second counts', [ok(mild), ok(steady)], 2, [1], 'measured again'),
        ('slow steps, then steady: the second counts', [ok(slow), ok(steady)], 2, [1], 'measured again'),
        ('slow steps twice: both count', [ok(slow), ok(slow)], 2, [0, 1], 'in two runs'),
        ('slow steps, then a run that did not end: both, so the candidate is not measured', [ok(slow), died()], 2, [0, 1], 'exit code'),
        ('a run that did not end is not done again', [died(), ok(steady)], 1, [0], 'exit code'),
    ]
    for name, runs, ncall, kept, word in cases:
        left, told = list(runs), []
        got = mod.measure(lambda: left.pop(0), told.append)
        if len(runs) - len(left) != ncall or [id(r) for r in got] != [id(runs[i]) for i in kept]:
            raise Fail('unsteady runs, "%s": %d run(s) done and %d kept, expected %d and %d' % (name, len(runs) - len(left), len(got), ncall, len(kept)))
        if word and word not in got[-1]['note']:
            raise Fail('unsteady runs, "%s": the note is "%s", without "%s"' % (name, got[-1]['note'], word))
        if (ncall == 2) != (len(told) == 1):
            raise Fail('unsteady runs, "%s": said %s' % (name, told))
    # the real case: ngravtree=0 ngpusph=0 shared the machine in its first run (mean 34.77, median 25.92) and gave 15 in the second; the pair of the file is that one
    first = [15.9] * 10 + [25.92] * 10 + [34.0] * 5 + [116.17, 100.0, 90.0, 80.0, 62.15]
    if not mod.unsteady(first):
        raise Fail('unsteady runs: the steps of the real case (mean %.2f, median %.2f) are called steady' % (mod.statistics.mean(first), mod.statistics.median(first)))
    left = [ok(first), ok([15.0] * 30)]
    cs = []
    for pair, v in (((0, 0), None), ((0, 7), 22.89), ((2, 0), 13.81), ((2, 7), 14.46)):
        c = mod.Cand(*pair)
        c.runs = mod.measure(lambda: left.pop(0)) if v is None else [ok([v] * 30)]
        c.finish()
        cs.append(c)
    rec, best, eq = mod.advise([c for c in cs if c.g == 0], (0, 0), (0, 0))
    if rec is None or rec.pair != (0, 0) or len(cs[0].runs) != 1 or 'measured again' not in cs[0].note or abs(cs[0].mean - 15.0) > 1e-9:
        raise Fail('unsteady runs, the real case: advised %s with ngravtree=0 ngpusph=0 at %s ms a step (%d run(s), note "%s")'
                   % (rec.pair if rec else None, cs[0].mean, len(cs[0].runs), cs[0].note))
    text = '\n'.join(mod.advice_lines(cs, *(mod.advise(cs, (2, 7), (0, 0)) + ((2, 7), (0, 0), 0, 0, 35))))
    if not re.search(r'To keep the same gravity nothing needs to change', text):
        raise Fail('unsteady runs, the real case: the advice does not keep the pair of the file\n%s' % text)
    return len(cases) + 1

def t_autotune(ctx):
    """sph_autotune.py tries the candidate pairs of ngravtree and ngpusph on a run folder, leaves the folder as it was, and advises one of the pairs it measured.

    The tool runs a few steps of a small star for each candidate (GPU build: ngravtree 0 and 2 x ngpusph 0 and 7; CPU build: ngravtree 0 and 1, and 2, which the CPU build refuses), of the same
    star restarted from a dump (a folder with restartrad.sph and no sph.init), and of a periodic box (ngpusph=7 is not done on the GPU there); a folder with neither sph.init nor
    restartrad.sph stops the tool with a message of its own (exit code 2) before anything runs; with ngpusph=3 written in sph.input, a pair that is not among the candidates, the table has it
    too, marked as the pair of the file; and with the pair of the file the only candidate it is the one advised, with "Nothing to change".  The advice is also tried on candidates with step
    times that are written in the test (the pair of the file kept when it is equivalent, the line "as it is now", the warning about differences below 10% with one repetition), and the second measure of a candidate whose
    steps were not steady on runs with steps that are written in the test.  Checked: the table has the expected candidates with the status the build must give them (measured, died, or changed by the
    code, with the reason from log0.sph), the pair the automatic values choose is read from log0.sph, the advice is one of the measured pairs, every file of the folder (also the
    leftovers of an earlier run, which the candidates must not take) has the same sha256 after, the work folder holds only autotune.txt and autotune.csv, and no process is left.
    No time is checked.
    """
    out = ['advice on fixed times: %d cases' % autotune_advice_checks(), 'unsteady runs on fixed steps: %d cases' % autotune_measure_checks()]
    star = dict(POLY, tf=1000, ngravtree=0)
    box_d = ctx.dir('at_pbox_setup')
    box = periodic_box_setup(box_d)
    box.update(tf=1000, ngravtree=0)
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        cpu = exe.endswith('_cpu_sph')
        if cpu:
            star_want = {(0, 0): 'ok', (1, 0): 'ok', (2, 0): 'died'}
            star_args = ['--gravity', '0,1,2']
        else:
            star_want = {(0, 0): 'ok', (0, 7): 'ok', (2, 0): 'ok', (2, 7): 'ok'}
            star_args = []
        # ngpusph=3 written: not among the candidates, so it is added; the CPU build does not do it (no GPU code)
        hand3_want = dict(star_want)
        hand3_want[(0, 3)] = 'changed' if cpu else 'ok'
        # a dump of the star to restart from: what the code writes as out*.sph has the format of restartrad.sph
        dd = ctx.dir('at_%s_dump' % tag)
        p, e = run(exe, dd, np=1, **dict(POLY, tf=0.2, dtout=1))
        dumps = sorted(f for f in os.listdir(dd) if f.startswith('out') and f.endswith('.sph'))
        if not dumps:
            raise Fail('%s build: the run that should make the dump to restart from wrote none\n%s' % (tag, (p.stdout + p.stderr)[-800:]))
        # the second case: ngr=0 in a periodic box, where the GPU does not do the SPH: ngpusph=7 is "changed" in the GPU build (periodic box) and in the CPU build (no GPU code)
        # (the star restarted from its dump has no sph.init: the code opens it only when there is no restartrad.sph)
        for label, init, settings, want, extra in (('star', "'1es'", star, star_want, star_args),
                                                   ('restart', None, star, star_want, star_args),
                                                   ('box', "'pbx'", box, {(0, 0): 'ok', (0, 7): 'changed'}, ['--sph', '0,7']),
                                                   ('hand3', "'1es'", dict(star, ngpusph=3), hand3_want, star_args),
                                                   ('only', "'1es'", dict(star, ngpusph=0), {(0, 0): 'ok'}, ['--gravity', 'keep', '--sph', '0'])):
            d = ctx.dir('at_%s_%s' % (tag, label))
            shutil.copy(exe, os.path.join(d, 'run_sph'))
            os.chmod(os.path.join(d, 'run_sph'), 0o755)
            if label == 'box':
                shutil.copy(os.path.join(box_d, 'box.sph'), os.path.join(d, 'box.sph'))
            if init is None:
                shutil.copy(os.path.join(dd, dumps[-1]), os.path.join(d, 'restartrad.sph'))
            else:
                open(os.path.join(d, 'sph.init'), 'w').write(' &INITT\n INAME=%s\n &END\n' % init)
            open(os.path.join(d, 'sph.input'), 'w').write(' &input\n%s\n &end\n' % '\n'.join(' %s=%s, ! %s' % (k, v, k) for k, v in settings.items()))
            # what an earlier run leaves, and a file large enough to be linked, not copied
            for n in ('energy0.sph', 'log0.sph', 'out0001.sph'):
                open(os.path.join(d, n), 'w').write('an earlier run %s\n' % n)
            with open(os.path.join(d, 'big.dat'), 'wb') as f:
                f.truncate(20 * 1024 * 1024)
            before = tree_sha(d)
            p = sh([sys.executable, AUTOTUNE, '--dir', d, '--exe', os.path.join(d, 'run_sph'), '--launch', 'mpirun --oversubscribe --bind-to none -np 1', '--steps', '6', '--warmup', '2',
                    '--timeout', '120'] + extra, check=False, timeout=900)
            where = '%s build, %s' % (tag, label)
            if p.returncode != 0:
                raise Fail('%s: sph_autotune exited with %d\n%s' % (where, p.returncode, (p.stdout + p.stderr)[-1500:]))
            if tree_sha(d) != before:
                raise Fail('%s: a file of the folder of the run changed' % where)
            work = glob.glob(os.path.join(d, 'autotune_*'))
            if len(work) != 1 or sorted(os.listdir(work[0])) != ['autotune.csv', 'autotune.txt']:
                raise Fail('%s: the work folder should hold autotune.csv and autotune.txt only, it holds %s' % (where, [sorted(os.listdir(w)) for w in work]))
            left = procs_in(d)
            if left:
                raise Fail('%s: processes are still running in the folder of the run: %s' % (where, left))
            rows = list(csv.DictReader(open(os.path.join(work[0], 'autotune.csv'))))
            cand = dict(((int(r['ngravtree']), int(r['ngpusph'])), r) for r in rows if r['kind'] == 'grid')
            if set(cand) != set(want):
                raise Fail('%s: the candidates are %s, expected %s' % (where, sorted(cand), sorted(want)))
            for pair, status in sorted(want.items()):
                r = cand[pair]
                if r['status'] != status:
                    raise Fail('%s: ngravtree=%d ngpusph=%d has status %s, expected %s (%s)' % (where, pair[0], pair[1], r['status'], status, r['note']))
                if status == 'ok' and not (int(r['steps']) >= 3 and float(r['mean_ms']) > 0 and float(r['median_ms']) > 0):
                    raise Fail('%s: ngravtree=%d ngpusph=%d has no step times: %s' % (where, pair[0], pair[1], r))
                if status == 'changed' and not re.search(r'periodic box|no GPU code', r['note']):
                    raise Fail('%s: ngravtree=%d ngpusph=%d is changed but the note does not give the reason of log0.sph: %s' % (where, pair[0], pair[1], r['note']))
            # the pair that sph.input gives now is a candidate and is marked: ngravtree and ngpusph as written, or ngpusph=-1 completed with what the code chooses for the gravity of the file
            dflt = [r for r in rows if r['kind'] == 'default']
            user_pair = (0, settings['ngpusph']) if 'ngpusph' in settings else ((0, int(dflt[0]['chose_ngpusph'])) if len(dflt) == 1 else None)
            mine = [pair for pair, r in cand.items() if r['your_sph_input'] == '1']
            if mine != [user_pair]:
                raise Fail('%s: the pair of sph.input is %s, the table marks %s' % (where, user_pair, mine))
            if not re.search(r'(?i)your sph\.input as it is now \(ngravtree=0, ngpusph=%d' % settings.get('ngpusph', -1), open(os.path.join(work[0], 'autotune.txt')).read()):
                raise Fail('%s: autotune.txt has no line about sph.input as it is now' % where)
            # what the code chooses with the automatic values, from its log
            auto = [r for r in rows if r['kind'] == 'auto']
            if len(auto) != 1 or not re.match(r'^\d$', auto[0]['chose_ngravtree']) or not re.match(r'^\d+$', auto[0]['chose_ngpusph']):
                raise Fail('%s: the automatic choice was not read from log0.sph: %s' % (where, auto))
            if cpu and auto[0]['chose_ngpusph'] != '0':
                raise Fail('%s: the CPU build chose ngpusph=%s' % (where, auto[0]['chose_ngpusph']))
            # the advice is a pair that was measured: the lines "ngravtree = N" and "ngpusph = M" of autotune.txt
            text = open(os.path.join(work[0], 'autotune.txt')).read()
            advised = [(int(a), int(b)) for a, b in re.findall(r'^ +ngravtree = (-?\d+)\n +ngpusph = (-?\d+)$', text, re.M)]
            rec = [(int(r['ngravtree']), int(r['ngpusph'])) for r in rows if r['recommended'] == '1']
            if not advised and 'Nothing to change' in text and len(rec) == 1:
                advised = rec                  # nothing to change: the pair of the file is the one advised, there are no lines to write
            if not advised or len(rec) != 1 or rec[0] not in advised or any(cand.get(a, {}).get('status') != 'ok' for a in advised):
                raise Fail('%s: the advice %s (csv: %s) is not a measured pair\n%s' % (where, advised, rec, text[-1200:]))
            # the pair of the file within 3% of the fastest (2.9, the table has two decimals): it is the one advised, the numbers of this run being what they are
            if user_pair in cand and cand[user_pair]['status'] == 'ok' and float(cand[user_pair]['percent_vs_fastest']) <= 2.9 and rec[0] != user_pair:
                raise Fail('%s: the pair of sph.input %s is within 3%% of the fastest but the advised pair is %s\n%s' % (where, user_pair, rec[0], text[-1200:]))
            if label == 'only' and (rec != [(0, 0)] or 'Nothing to change' not in text):
                raise Fail('%s: with the pair of the file the only candidate the advice should be that pair and "Nothing to change"\n%s' % (where, text[-1200:]))
            out.append('%s %s: %s, advised %s' % (tag, label, ' '.join('%d/%d %s' % (a, b, st) for (a, b), st in sorted(want.items())), ','.join('%d/%d' % a for a in advised)))
    # neither sph.init nor restartrad.sph: not a run that is ready to start, so the tool says so and stops (exit code 2), without making a work folder
    exe0 = ctx.exe or ctx.cpu_exe
    d = ctx.dir('at_nothing')
    shutil.copy(exe0, os.path.join(d, 'run_sph'))
    os.chmod(os.path.join(d, 'run_sph'), 0o755)
    open(os.path.join(d, 'sph.input'), 'w').write(' &input\n%s\n &end\n' % '\n'.join(' %s=%s,' % (k, v) for k, v in star.items()))
    before = tree_sha(d)
    p = sh([sys.executable, AUTOTUNE, '--dir', d, '--exe', os.path.join(d, 'run_sph'), '--launch', 'mpirun --oversubscribe --bind-to none -np 1'], check=False, timeout=120)
    if p.returncode != 2 or 'neither sph.init nor restartrad.sph' not in p.stderr:
        raise Fail('a folder without sph.init and without restartrad.sph: sph_autotune exited with %d and said\n%s' % (p.returncode, (p.stdout + p.stderr)[-800:]))
    if glob.glob(os.path.join(d, 'autotune_*')) or tree_sha(d) != before:
        raise Fail('a folder without sph.init and without restartrad.sph: the tool made a work folder or changed the folder')
    out.append('no sph.init and no restartrad.sph: exit code 2 and the message')
    return 'sph_autotune measured the candidates, left the folder as it was and advised a measured pair: ' + '; '.join(out)

def t_gpu_multidev(ctx):
    """The SPH and the forces with several devices for the rank (SPHGPU_NDEV: logical devices dealt out round the GPUs) run to the end and agree with one device.

    SPHGPU_NDEV=K (a variable of the tests, see docs/source/using/gpu_sph.rst) makes the SPH use K logical devices on the GPU or GPUs of the rank, each with its own stream and buffers: one
    GPU then gives the code paths and the sums of K devices (the times are not those of K GPUs).  The unrelaxed polytrope is run with ngpusph=3 and ngpusphcheck=2 with 1, 2 and 4 logical
    devices: every run must finish, log0.sph must say that the forces are on the GPU, SPHGPU_PROF=1 must say that the devices were 1, 2 and 4, the differences that ngpusphcheck=2 writes
    must be below 1e-12 of the acceleration of a particle and 1e-10 of du/dt, and the energies of every row must be those of one device to 1e-9.  With 3 logical devices and ngpusph=7 the
    dump and the energies must not depend on SPHGPU_FLAGMOD (7, 2 or none): the particles that the CPU solves in place of the GPU do not change how the forces are summed.
    """
    out = []
    if not ctx.exe:
        raise Fail('no GPU executable')
    res = {}
    saved = {k: os.environ.get(k) for k in ('SPHGPU_NDEV', 'SPHGPU_PROF')}
    try:
        for nd in (1, 2, 4):
            os.environ['SPHGPU_NDEV'] = str(nd)
            os.environ['SPHGPU_PROF'] = '1'
            d = ctx.dir('md_%d' % nd)
            p, e = run(ctx.exe, d, np=1, **dict(POLY, nrelax=0, tf=1, dtout=0.5, ngpusph=3, ngpusphcheck=2))
            log = open(os.path.join(d, 'log0.sph')).read() if os.path.exists(os.path.join(d, 'log0.sph')) else ''
            if 'ngpusph: the pair sums (forces) on the GPU' not in log:
                raise Fail('%d logical devices: log0.sph does not say that the forces are on the GPU\n%s' % (nd, (p.stdout + p.stderr)[-600:]))
            if not re.search(r'%d devices' % nd, p.stderr):
                raise Fail('%d logical devices: SPHGPU_PROF=1 does not report %d devices' % (nd, nd))
            lines = [l for l in log.splitlines() if 'ngpusphcheck forces:' in l]
            if not lines:
                raise Fail('%d logical devices: ngpusphcheck=2 wrote no line of differences' % nd)
            worst = worstdu = 0.0
            for l in lines:
                f = l.split()
                a = float(f[f.index('a_rel_max') + 1])
                du = float(f[f.index('du_max') + 1]) / max(float(f[f.index('du_ref') + 1]), 1e-300)
                worst, worstdu = max(worst, a), max(worstdu, du)
            if worst > 1e-12 or worstdu > 1e-10:
                raise Fail('%d logical devices: the forces on the GPU differ from the CPU by %.2e of a (limit 1e-12) and %.2e of du/dt (limit 1e-10)' % (nd, worst, worstdu))
            res[nd] = energies(e)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    for nd in (2, 4):
        if len(res[nd]) != len(res[1]):
            raise Fail('%d logical devices give another number of rows than one' % nd)
        for r1, rk in zip(res[1], res[nd]):
            for k, name in ((1, 'W'), (3, 'U'), (4, 'Etot')):
                close(rk[k], r1[k], 1e-9, '%s with %d logical devices against 1' % (name, nd))
        out.append('%d devices: %d rows' % (nd, len(res[nd])))
    # With several devices a step with particles the CPU solves (more than 128 candidates; SPHGPU_FLAGMOD=K leaves every Kth particle to the CPU as if they had) is summed as the
    # other steps are: the results do not depend on which steps have such particles.  ngpusph=7, no check against the CPU: the bytes of the dump and the energies of every row.
    ref = None
    saved = {k: os.environ.get(k) for k in ('SPHGPU_NDEV', 'SPHGPU_FLAGMOD')}
    try:
        os.environ['SPHGPU_NDEV'] = '3'
        for fm in (0, 7, 2):
            os.environ['SPHGPU_FLAGMOD'] = str(fm)
            d = ctx.dir('md_fm%d' % fm)
            p, e = run(ctx.exe, d, np=1, **dict(POLY, nrelax=0, tf=1, dtout=1, ngpusph=7))
            names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
            if not names:
                raise Fail('3 logical devices, SPHGPU_FLAGMOD=%d: no dump was written\n%s' % (fm, (p.stdout + p.stderr)[-800:]))
            got = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
            if ref is None:
                ref = got
            elif got != ref:
                raise Fail('3 logical devices: SPHGPU_FLAGMOD=%d changes the energies or a dump: the sums depend on which particles the CPU solved' % fm)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    out.append('SPHGPU_FLAGMOD 7 and 2 give the bits of none')
    return 'logical devices run to the end, the check of the forces is clean, the energies are those of one device, and the particles solved by the CPU do not change the sums: ' + '; '.join(out)

def t_gpu_hostpath(ctx):
    """With one device the host side of a step (how the results of the smoothing lengths come back, when the velocities go to the device) does not change a bit.

    An unrelaxed polytrope is run with ngpusph=7 on one device: by default, with the results copied one chunk at a time (SPHGPU_SLOWDRAIN), with the velocities sent in the forces (SPHGPU_NOEARLY),
    with the check that the velocities the CPU holds are those that were sent early (SPHGPU_FECHECK: the run stops if they are not), and with every 7th and every 2nd particle left to the CPU
    (SPHGPU_FLAGMOD: 1400 and 5000 of them, the second more than the device lists by itself) with and without the one-chunk copy, and with every 100th (100 of them: few enough to be
    solved without a tree).  The same with the particles in ten chunks (SPHGPU_CHUNK=1024), in order and one chunk at a time.  The energies of every row and the bytes of every dump must be those of
    the default.  The runs with SPHGPU_SLOWDRAIN and SPHGPU_NOEARLY are the code as it was before the host side was changed.
    """
    out = []
    if not ctx.exe:
        raise Fail('no GPU executable')
    modes = (('default', {}), ('slow', {'SPHGPU_SLOWDRAIN': '1'}), ('noearly', {'SPHGPU_NOEARLY': '1'}), ('check', {'SPHGPU_FECHECK': '1'}),
             ('fm7', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_FECHECK': '1'}), ('fm7slow', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_SLOWDRAIN': '1'}),
             ('fm2', {'SPHGPU_FLAGMOD': '2', 'SPHGPU_FECHECK': '1'}), ('fm2slow', {'SPHGPU_FLAGMOD': '2', 'SPHGPU_SLOWDRAIN': '1'}),
             ('fm100', {'SPHGPU_FLAGMOD': '100', 'SPHGPU_FECHECK': '1'}), ('chunks', {'SPHGPU_CHUNK': '1024'}), ('chunksslow', {'SPHGPU_CHUNK': '1024', 'SPHGPU_SLOWDRAIN': '1'}),
             ('chunksfm7', {'SPHGPU_CHUNK': '1024', 'SPHGPU_FLAGMOD': '7', 'SPHGPU_FECHECK': '1'}))
    names_env = sorted(set(k for _, env in modes for k in env))
    saved = {k: os.environ.get(k) for k in names_env}
    ref = None
    try:
        for mode, env in modes:
            for k in names_env:
                os.environ.pop(k, None)
            os.environ.update(env)
            d = ctx.dir('hp_%s' % mode)
            p, e = run(ctx.exe, d, np=1, **dict(POLY, nrelax=0, tf=1, dtout=1, ngpusph=7))
            names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
            if not names:
                raise Fail('ngpusph=7, mode %s: no dump was written\n%s' % (mode, (p.stdout + p.stderr)[-800:]))
            got = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
            if ref is None:
                ref = got
            elif got[0] != ref[0]:
                raise Fail('ngpusph=7, mode %s changes the energies of the default' % mode)
            elif got[1] != ref[1]:
                raise Fail('ngpusph=7, mode %s changes a dump of the default' % mode)
            out.append('%s: %d rows, %d dumps' % (mode, len(got[0]), len(got[1])))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'one device, ngpusph=7: the results copied in one piece or by chunks, the velocities sent early or in the forces, and particles left to the CPU give the same bits: ' + '; '.join(out)

def t_gpu_integ(ctx):
    """With one device the device goes on by itself with the integration of the step, and no bit of any result changes.

    After the forces the device makes the corrector of the step and the predictor of the next one, with the step dt that it takes from the candidates it sends to the CPU, and starts the smoothing
    lengths of the next step while the CPU does what it always did; at the smoothing lengths the CPU compares a sum of the bits of what the device used with its own and collects the results if
    the sums are equal.  An unrelaxed polytrope (nrelax=0, the gravity of the tree on the GPU) is run with ngpusph=7 and 3: by default, with SPHGPU_NOINT=1 (the step as it was), with SPHGPU_INTCHECK=1 (every
    array the device holds is compared with the CPU's at every step, bit by bit, and the run stops at a difference), and with every 7th particle left to the CPU (SPHGPU_FLAGMOD) with the check and
    without the integration on the device; with 7 also with the pressure for the forces made by the CPU (SPHGPU_NOEOS), with the gravity started before the forces
    (SPHGPU_GRAVFIRST), with the construction of the tree never and always interrupted by the forces (SPHGPU_TREESPLIT=0, 1), with the forces not queued behind the smoothing lengths
    (SPHGPU_NOAHEAD), with the step dt of the CPU (SPHGPU_NODTDEV) and with a wrong last bit in every 3rd dt that the device makes (SPHGPU_DTWRONG: what it did with it must be dropped) and with the path of the devices with slow and with fast double precision (SPHGPU_FASTDP), and all of these in a relaxation with the plain drag (nrelax=1); and in a relaxation with the gravity in the dt (cn2) in which every visit of the tree is done again (STARSMASHER_TREE_POOL).  The energies of every row and the bytes of every dump must be those of
    SPHGPU_NOINT=1, and log0.sph must say that the device went on and was collected.
    """
    out = []
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=1, ngravtree=2, treeacc=0.45, nleafgrav=24, ntie=0, nfew=0)
    paths = (('noeos', {'SPHGPU_NOEOS': '1'}), ('gravfirst', {'SPHGPU_GRAVFIRST': '1'}), ('split0', {'SPHGPU_TREESPLIT': '0'}), ('split1', {'SPHGPU_TREESPLIT': '1'}),
             ('noahead', {'SPHGPU_NOAHEAD': '1'}), ('nodtdev', {'SPHGPU_NODTDEV': '1'}), ('dtwrong', {'SPHGPU_DTWRONG': '3', 'SPHGPU_INTCHECK': '1'}),
             ('dp0', {'SPHGPU_FASTDP': '0'}), ('dp1', {'SPHGPU_FASTDP': '1'}))
    heavy = {'STARSMASHER_TREE_HEAVY': '24'}
    cases = (('g7', dict(ngpusph=7), (('off', {'SPHGPU_NOINT': '1'}), ('default', {}), ('check', {'SPHGPU_INTCHECK': '1'})) + paths +
                                      (('fm7check', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_INTCHECK': '1'}), ('fm7off', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_NOINT': '1'}),
                                       ('fm7dp0', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_FASTDP': '0'}), ('fm7dp1', {'SPHGPU_FLAGMOD': '7', 'SPHGPU_FASTDP': '1'}),
                                       ('fm100', {'SPHGPU_FLAGMOD': '100'}), ('fm100check', {'SPHGPU_FLAGMOD': '100', 'SPHGPU_INTCHECK': '1'}), ('fm100off', {'SPHGPU_FLAGMOD': '100', 'SPHGPU_NOINT': '1'}))),
             ('g3', dict(ngpusph=3), (('off', {'SPHGPU_NOINT': '1'}), ('default', {}), ('check', {'SPHGPU_INTCHECK': '1'}))),
             ('relax', dict(ngpusph=7, nrelax=1, trelax=1.0), (('off', {'SPHGPU_NOINT': '1'}), ('default', {}), ('check', {'SPHGPU_INTCHECK': '1'})) + paths),
             # the gravity is in the dt (cn2) and the pool of the chunks of the heavy leaves is always too small: each visit is done again after the device has read its results
             ('redo', dict(ngpusph=7, nrelax=1, trelax=1.0, n=3000, treeacc=0.3, nleafgrav=8, cn2='0.02d0', tf=0.3, dtout=0.3),
              (('off', dict(heavy, SPHGPU_NOINT='1')), ('default', heavy), ('pool', dict(heavy, STARSMASHER_TREE_POOL='20')),
               ('poolcheck', dict(heavy, STARSMASHER_TREE_POOL='20', SPHGPU_INTCHECK='1')))))
    names_env = sorted(set(k for _, _, modes in cases for _, env in modes for k in env))
    saved = {k: os.environ.get(k) for k in names_env}
    try:
        for tag, extra, modes in cases:
            ref = None
            fm = {}
            for mode, env in modes:
                for k in names_env:
                    os.environ.pop(k, None)
                os.environ.update(env)
                d = ctx.dir('gi_%s_%s' % (tag, mode))
                p, e = run(ctx.exe, d, np=1, **dict(base, **extra))
                names = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
                if p.returncode != 0 or 'less room than the ones of the entries' in p.stderr:
                    raise Fail('%s, mode %s: the run stopped (code %d) or complained\n%s' % (tag, mode, p.returncode, (p.stdout + p.stderr)[-1500:]))
                if mode.startswith('pool') and 'the pool of 20 chunks' not in p.stderr:
                    raise Fail('%s, mode %s: no visit was done again' % (tag, mode))
                if not names:
                    raise Fail('ngpusph=%s, mode %s: no dump was written\n%s' % (extra['ngpusph'], mode, (p.stdout + p.stderr)[-800:]))
                got = (energies(e), [(f, open(os.path.join(d, f), 'rb').read()) for f in names])
                if mode.startswith('fm'):
                    pass            # (compared with the other runs with the same particles left to the CPU, below)
                elif ref is None:
                    ref = got
                elif got[0] != ref[0]:
                    raise Fail('ngpusph=%s, mode %s changes the energies of the step as it was' % (extra['ngpusph'], mode))
                elif got[1] != ref[1]:
                    raise Fail('ngpusph=%s, mode %s changes a dump of the step as it was' % (extra['ngpusph'], mode))
                log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
                m = re.search(r'integration on the device: steps asked (\d+), started (\d+), collected (\d+), dropped because the sums differed (\d+)', log)
                if mode in ('default', 'check') and (not m or int(m.group(3)) == 0):
                    raise Fail('%s, mode %s: the device did not go on by itself (log0.sph: %s)' % (tag, mode, m.group(0) if m else 'no counters'))
                if mode in ('default', 'check') and int(m.group(4)) != 0:
                    raise Fail('ngpusph=%s, mode %s: the sums of the check differed %s times' % (extra['ngpusph'], mode, m.group(4)))
                if mode == 'off' and m:
                    raise Fail('SPHGPU_NOINT=1 did not turn the integration on the device off')
                out.append('%s %s: %d rows, %d dumps%s' % (tag, mode, len(got[0]), len(got[1]), ', collected %s of %s' % (m.group(3), m.group(2)) if m else ''))
                a = re.search(r'forces queued behind the smoothing lengths (\d+), used (\d+)', log)
                b = re.search(r'went on with the dt made there (\d+) times, dt with other bits than the one of the CPU (\d+)', log)
                if extra['ngpusph'] == 7 and mode in ('default', 'check', 'fm100', 'fm100check') and (not a or int(a.group(2)) == 0):
                    raise Fail('%s, mode %s: the forces were not queued behind the smoothing lengths (log0.sph: %s)' % (tag, mode, a.group(0) if a else 'no counters'))
                if mode == 'noahead' and (not a or int(a.group(1)) != 0):
                    raise Fail('SPHGPU_NOAHEAD=1 did not turn off the forces queued behind the smoothing lengths')
                if mode == 'default' and (not b or int(b.group(1)) == 0):
                    raise Fail('%s, mode %s: the device did not go on with the dt it makes (log0.sph: %s)' % (tag, mode, b.group(0) if b else 'no counters'))
                if mode == 'nodtdev' and (not b or int(b.group(1)) != 0):
                    raise Fail('SPHGPU_NODTDEV=1 did not turn off the dt made on the device')
                if mode == 'dtwrong' and (not b or int(b.group(2)) == 0):
                    raise Fail('SPHGPU_DTWRONG=3: no wrong dt was found')
                if mode.startswith('fm'):
                    k = re.match(r'fm\d+', mode).group(0)
                    if k not in fm:
                        fm[k] = got
                    elif got[0] != fm[k][0] or got[1] != fm[k][1]:
                        raise Fail('with particles left to the CPU (%s) the integration on the device changes a bit' % mode)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'one device: the integration on the device (with the candidates of dt), with the check against the CPU at every step and with particles left to the CPU, gives the bits of the step as it was: ' + '; '.join(out)

# --------------------------------------------------------------- HDF5 -----

def t_hdf5_dump(ctx):
    """nhdf5=1 writes an out*.h5 that holds exactly what out*.sph holds.

    The two files are compared bit for bit, column by column (the floats
    through their bit patterns) and entry by entry of the header.  nhdf5=2 must
    write the same out*.h5 and no out*.sph, and restartrad.sph stays native.
    A build without the HDF5 writer stops a run that asks for nhdf5>0 (in init,
    with a message), and the test is skipped then, as it is when h5py is
    missing.  Build with make HDF5=1, or run the suite with --hdf5, to run it.
    """
    import glob, gzip
    try:
        import numpy, h5py                                   # noqa: F401
    except ImportError as e:
        raise Skip('needs numpy and h5py (%s)' % e)
    sys.path.insert(0, os.path.join(ROOT, 'parallel_bleeding_edge', 'bin'))
    import StSm_snapshot as ss

    s = dict(POLY, tf=2, dtout=1)
    d = ctx.dir('hdf5_dump')
    p, _ = run(ctx.exe, d, np=ctx.np, nhdf5=1, **s)
    text = p.stdout + p.stderr
    if 'needs a build with make HDF5=1' in text:
        raise Skip('this build has no HDF5 writer; build with make HDF5=1 '
                   '(tests/run_tests.py --hdf5)')
    sph = sorted(glob.glob(os.path.join(d, 'out*.sph')))
    h5 = sorted(glob.glob(os.path.join(d, 'out*.h5')))
    if len(sph) < 2:
        raise Fail('the run wrote %d snapshots, expected at least 2\n' % len(sph)
                   + text[-800:])
    if [f[:-4] for f in sph] != [f[:-3] for f in h5]:
        raise Fail('nhdf5=1 wrote %s but %s' % ([os.path.basename(f) for f in h5],
                                                 [os.path.basename(f) for f in sph]))
    for a, b in zip(sph, h5):
        nd, bad, badh = ss.compare(a, b)
        if nd != len(ss.COLUMNS) or bad or badh:
            raise Fail('%s and %s differ: %d columns compared, columns %s, '
                       'header entries %s' % (os.path.basename(a),
                                              os.path.basename(b), nd, bad, badh))
    if os.path.exists(os.path.join(d, 'restartrad.sph')):
        if ss.is_hdf5(os.path.join(d, 'restartrad.sph')):
            raise Fail('restartrad.sph is not in the native format')
    log = open(os.path.join(d, 'log0.sph')).read()
    if len(re.findall(r'wall time writing out\d+\.h5 \(hdf5\)', log)) != len(h5):
        raise Fail('log0.sph does not give the time of each HDF5 write')

    # nhdf5=2: the same .h5 files, and no .sph
    d2 = ctx.dir('hdf5_dump_only')
    run(ctx.exe, d2, np=ctx.np, nhdf5=2, **s)
    if glob.glob(os.path.join(d2, 'out*.sph')):
        raise Fail('nhdf5=2 still wrote out*.sph')
    h5b = sorted(glob.glob(os.path.join(d2, 'out*.h5')))
    if [os.path.basename(f) for f in h5b] != [os.path.basename(f) for f in h5]:
        raise Fail('nhdf5=2 wrote %s, nhdf5=1 wrote %s'
                   % ([os.path.basename(f) for f in h5b],
                      [os.path.basename(f) for f in h5]))
    for a, b in zip(sph, h5b):
        nd, bad, badh = ss.compare(a, b)
        if bad or badh:
            raise Fail('nhdf5=2 gave %s, which differs from the nhdf5=1 run\'s '
                       '%s in columns %s, header entries %s'
                       % (os.path.basename(b), os.path.basename(a), bad, badh))

    # the other layout, with ueq and tthermal, needs the cooling tables
    gz = os.path.join(ROOT, 'example_input', 'sph.opacity.gz')
    extra = ''
    if os.path.exists(gz):
        d3 = ctx.dir('hdf5_dump_cooling')
        with gzip.open(gz, 'rb') as fi, open(os.path.join(d3, 'sph.opacity'), 'wb') as fo:
            shutil.copyfileobj(fi, fo)
        run(ctx.exe, d3, np=ctx.np, nhdf5=1, ncooling=1, **s)
        sph3 = sorted(glob.glob(os.path.join(d3, 'out*.sph')))
        h53 = sorted(glob.glob(os.path.join(d3, 'out*.h5')))
        if not sph3 or len(sph3) != len(h53):
            raise Fail('the ncooling=1 run wrote %d .sph and %d .h5'
                       % (len(sph3), len(h53)))
        for a, b in zip(sph3, h53):
            nd, bad, badh = ss.compare(a, b)
            if nd != len(ss.COLUMNS) + 2 or bad or badh:
                raise Fail('ncooling=1: %s differs from %s (%d columns, %s, %s)'
                           % (os.path.basename(b), os.path.basename(a), nd, bad, badh))
        extra = ', and with ncooling=1 (20 columns)'
    return ('%d snapshots: out*.h5 equals out*.sph bit for bit (18 columns, 25 '
            'header entries); nhdf5=2 gives the same files without out*.sph%s'
            % (len(sph), extra))

def t_gpu_rebuild(ctx):
    """ngravrebuild=k makes the structure of the gravity tree every k steps and uses it, with the positions of each step, in between.

    An unrelaxed polytrope (nrelax=0) is run with the tree on the GPU.  ngravrebuild=1 (the default, and written) must give the bytes of the code without the option; with k=4 the
    energy stays close to that of k=1 (the nodes only get less compact), the result is the same for 1 and for 4 threads and with ngravoverlap=0 and 1, log0.sph counts the steps that
    kept the structure, a run that starts from the checkpoint written at step 1000 gives the last dump of the run that went on, and values outside 1..16 are refused.
    """
    out = []
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1.5, dtout=0.5, n=2000, ngravtree=2, treeacc=0.45, nleafgrav=24)
    def dumps(d):
        return [(f, open(os.path.join(d, f), 'rb').read()) for f in sorted(os.listdir(d)) if f.startswith('out') and f.endswith('.sph')]
    def same(x, y):
        # the header holds tjumpahead (bytes 88..95), which a run that starts from a file writes as it was given and the other as it computed it: nothing reads it back
        return len(x) == len(y) and x[:88] == y[:88] and x[96:] == y[96:]
    def go(tag, np=1, threads=None, **kw):
        d = ctx.dir('rb_%s' % tag)
        p, e = run(ctx.exe, d, np=np, threads=threads, **dict(base, **kw))
        if not dumps(d):
            raise Fail('%s: no dump was written\n%s' % (tag, (p.stdout + p.stderr)[-800:]))
        return d, energies(e), dumps(d)
    d1, e1, f1 = go('default')
    d1b, e1b, f1b = go('k1', ngravrebuild=1)
    if e1b != e1 or f1b != f1:
        raise Fail('ngravrebuild=1 changes the energies or a dump of the default')
    out.append('k=1: %d rows, %d dumps, the bytes of the default' % (len(e1), len(f1)))
    d4, e4, f4 = go('k4', ngravrebuild=4)
    if f4 == f1:
        raise Fail('ngravrebuild=4 gave the bytes of k=1: the structure was not kept')
    drift = max(abs(a[4] - b[4]) for a, b in zip(e4, e1)) / abs(e1[0][4])
    if len(e4) != len(e1) or drift > 5e-5:
        raise Fail('k=4 energy differs from k=1 by %.2e of the total (limit 5e-5), rows %d and %d' % (drift, len(e4), len(e1)))
    log = open(os.path.join(d4, 'log0.sph'), errors='replace').read()
    m = re.search(r'the structure of the tree was made\s+(\d+)\s+times and kept for\s+(\d+)\s+calls', log)
    if not m or int(m.group(2)) == 0:
        raise Fail('log0.sph does not say that steps kept the structure (%s)' % (m.group(0) if m else 'no line'))
    out.append('k=4: energy within %.1e of k=1 over %d rows, structure made %s times, kept for %s calls' % (drift, len(e4), m.group(1), m.group(2)))
    for tag, kw in (('t4', dict(threads=4)), ('ov0', dict(ngravoverlap=0)), ('ov1', dict(ngravoverlap=1))):
        d, e, f = go('k4' + tag, ngravrebuild=4, **kw)
        if e != e4 or f != f4:
            raise Fail('k=4 with %s does not give the bytes of k=4 with the defaults' % tag)
    out.append('k=4: the same bytes with 4 threads and with ngravoverlap 0 and 1')
    d16, e16, f16 = go('k16', ngravrebuild=16)
    da, ea, fa = go('auto', threads=4, ngravrebuild=-1)      # 4 threads: under the limit of the automatic value whatever OMP_NUM_THREADS is here
    if fa != f16 or 'ngravrebuild=-1 (auto)' not in open(os.path.join(da, 'log0.sph'), errors='replace').read():
        raise Fail('ngravrebuild=-1 with the tree on the GPU does not give the bytes of 16, or log0.sph does not say what was chosen')
    out.append('-1: the choice is 16 for the tree on the GPU, written in log0.sph')
    # a run that starts from the checkpoint restartrad.sph (written at step 1000, once: the run is shorter than 2000 steps) must give the last dump of the run that went on: the
    # structure is made at the first step after the checkpoint in both.  k=3 does not divide 1000, so a cycle of the run that went on is cut by the checkpoint
    for k in (1, 3):
        long = dict(base, tf=12, dtout='1.d30', ngravrebuild=k)
        d = ctx.dir('rb_long%d' % k)
        p, e = run(ctx.exe, d, np=1, **long)
        ck = os.path.join(d, 'restartrad.sph')
        if not dumps(d) or not os.path.exists(ck):
            raise Fail('k=%d: the run of %d rows wrote no checkpoint (it needs more than 1000 steps)\n%s' % (k, len(energies(e)), (p.stdout + p.stderr)[-500:]))
        r = ctx.dir('rb_restart%d' % k)
        shutil.copy(ck, os.path.join(r, 'restartrad.sph'))
        p, e2 = run(ctx.exe, r, np=1, **long)
        a_, b_ = dumps(d)[-1], dumps(r)[-1] if dumps(r) else (None, None)
        if b_[0] is None:
            raise Fail('k=%d: the run that starts from the checkpoint wrote no dump\n%s' % (k, (p.stdout + p.stderr)[-500:]))
        if not same(a_[1], b_[1]):
            raise Fail('k=%d: the last dump of the run that starts from the checkpoint of step 1000 differs from the one of the run that went on' % k)
        out.append('k=%d: the run started from the checkpoint of step 1000 gives the last dump of the run that went on' % k)
    for bad in (0, 17):
        p, e = run(ctx.exe, ctx.dir('rb_bad%d' % bad), np=1, **dict(base, ngravrebuild=bad))
        if os.path.exists(e) and os.path.getsize(e) > 0:
            raise Fail('ngravrebuild=%d was accepted' % bad)
        if 'ngravrebuild must be -1 or from 1 to 16' not in p.stdout + p.stderr:
            raise Fail('ngravrebuild=%d was refused without the message\n%s' % (bad, (p.stdout + p.stderr)[-500:]))
    out.append('0 and 17 are refused')
    return 'the structure of the gravity tree made every k steps: ' + '; '.join(out)

def t_gravity_device(ctx):
    """The device makes the particles of the visit of the gravity tree from what it already holds, and no bit changes.

    When the forces start the gravity (one device, ngpusph=7, ngravtree=2) the CPUs send the order of the particles in the tree, the nodes and the leaves, and the device makes the rest: the
    positions about the centre of mass, the masses, 2h and the largest 2h of the nodes.  An unrelaxed polytrope is run so and with SPHGPU_NOTREESRC=1 (the CPUs make all of it), and
    the energies and the dumps must have the same bytes: as it is, with 1 and 4 threads, with the construction of the tree never and always interrupted by the forces (SPHGPU_TREESPLIT), with ngravorder=4, with the structure of the tree kept (ngravrebuild=4)
    and the gravity found every 4 steps (ngravevery=4), with particles left to the CPU (SPHGPU_FLAGMOD), with the forces in single precision (ngpusphprec=1 and 2, each
    against itself; also not queued in advance, SPHGPU_NOAHEAD), with heavy leaves (STARSMASHER_TREE_HEAVY) and in a relaxation.  log0.sph counts the visits
    made this way: some with the default, none with the switch.  Where it cannot be done there are none and the bytes are the same too: with a point particle, whose
    force is not the visit's alone, with block steps, and with two devices (SPHGPU_NDEV).
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7, ngravdevtree=0, nfew=0)
    names_env = ('SPHGPU_NOTREESRC', 'SPHGPU_TREESPLIT', 'SPHGPU_FLAGMOD', 'SPHGPU_NOAHEAD', 'SPHGPU_NDEV', 'STARSMASHER_TREE_HEAVY')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star = [], []
    def go(tag, env, th=None, init=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gd_%s' % tag)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        p, e = run(ctx.exe, d, np=1, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        m = re.search(r'the device made the particles of (\d+) of the (\d+) visits', open(os.path.join(d, 'log0.sph'), errors='replace').read())
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
    cases = (('plain', {}, {}, True), ('t1', {}, dict(th=1), True), ('t4', {}, dict(th=4), True), ('split0', {'SPHGPU_TREESPLIT': '0'}, {}, True), ('split1', {'SPHGPU_TREESPLIT': '1'}, {}, True),
             ('order4', {}, dict(ngravorder=4, treeacc=0.6), True), ('rebuild4', {}, dict(ngravrebuild=4), True), ('every4', {}, dict(ngravevery=4), True),
             ('all', {'SPHGPU_TREESPLIT': '1'}, dict(ngravorder=4, treeacc=0.6, ngravrebuild=3, ngravevery=4, th=3), True),
             ('fm7', {'SPHGPU_FLAGMOD': '7'}, {}, True), ('fm100', {'SPHGPU_FLAGMOD': '100'}, {}, True), ('prec1', {}, dict(ngpusphprec=1), True), ('prec2', {}, dict(ngpusphprec=2), True),
             ('prec2_fast', {}, dict(ngpusphprec=2, ngravorder=4, treeacc=0.6, nvpred=3, cn3='0.3d0', hnewton='3d-4'), True), ('prec2_noahead', {'SPHGPU_NOAHEAD': '1'}, dict(ngpusphprec=2), True),
             ('prec2_fm7', {'SPHGPU_FLAGMOD': '7'}, dict(ngpusphprec=2), True), ('heavy', {'STARSMASHER_TREE_HEAVY': '24'}, {}, True),
             ('relax', {}, dict(nrelax=1, trelax=1.0), True), ('point', {}, hole, False), ('block', {}, dict(nblock=1), False), ('ndev2', {'SPHGPU_NDEV': '2'}, {}, False))
    try:
        for tag, env, kw, some in cases:
            a = go(tag, env, **kw)
            if not star:
                star.append(a[1][-1][1])
            b = go(tag + '_off', dict(env, SPHGPU_NOTREESRC='1'), **kw)
            if a[0] != b[0] or a[1] != b[1]:
                raise Fail('%s: the energies or a dump are not those of the visits whose particles the CPUs make' % tag)
            if b[2][0]:
                raise Fail('SPHGPU_NOTREESRC=1 did not turn it off')
            if (a[2][0] > 0) != some:
                raise Fail('%s: the device made the particles of %d of the %d visits' % ((tag,) + a[2]))
            out.append('%s: %d of %d' % ((tag,) + a[2]) if some else '%s: none' % tag)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the visits whose particles the device made give the bytes of the others: ' + ', '.join(out)

def t_gpu_direct(ctx):
    """The device puts its results in the arrays of the CPU by itself, and no bit changes.

    With one rank, one device, shared steps, ngpusph=7 and ngravtree=2 the smoothing lengths, densities, pressures, du/dt, div v, accelerations and the potential are written by the device into the
    arrays of the CPU, in the order of the particles.  An unrelaxed polytrope is run so and with SPHGPU_NODIRECT=1 (the CPUs put the results in place): the energies and the dumps must have the same
    bytes.  As it is, with 1 and 4 threads, with ngravorder=4, with ngravrebuild, with nvpred=2 and 3, with hnewton, with the pair sums in single precision (ngpusphprec=1, each against itself),
    with particles left to the CPU (SPHGPU_FLAGMOD), with both kinds of pair kernels (SPHGPU_FASTDP), with the forces not queued in advance (SPHGPU_NOAHEAD), with dt decided by the CPU
    (SPHGPU_NODTDEV) or made wrong now and then by the device (SPHGPU_DTWRONG), with the construction of the tree never and always interrupted (SPHGPU_TREESPLIT), in a relaxation, and with visits of the
    gravity that must be done again (STARSMASHER_TREE_HEAVY and STARSMASHER_TREE_POOL), after which the CPUs make the accelerations again, and with a point particle.  log0.sph counts the steps: some with the default, none with
    the switch.  Where it cannot be done there are none and the bytes are the same too: gravity found every 4 steps with SPHGPU_NORATE=1, no integration on the device, gravity started before the forces, block steps, two
    devices.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7, nfew=0)
    names_env = ('SPHGPU_NODIRECT', 'SPHGPU_NORATE', 'SPHGPU_TREESPLIT', 'SPHGPU_FLAGMOD', 'SPHGPU_NDEV', 'SPHGPU_FASTDP', 'SPHGPU_NOAHEAD', 'SPHGPU_NODTDEV', 'SPHGPU_DTWRONG', 'SPHGPU_NOINT', 'SPHGPU_GRAVFIRST',
                 'STARSMASHER_TREE_HEAVY', 'STARSMASHER_TREE_POOL')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star = [], []
    def go(tag, env, th=None, init=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gdir_%s' % tag)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        p, e = run(ctx.exe, d, np=1, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        m = re.search(r'by the device in steps (\d+), the accelerations made again by the CPU in (\d+)', open(os.path.join(d, 'log0.sph'), errors='replace').read())
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
    cases = [('plain', {}, {}, True), ('t1', {}, dict(th=1), True), ('t4', {}, dict(th=4), True), ('order4', {}, dict(ngravorder=4, treeacc=0.6), True), ('rebuild4', {}, dict(ngravrebuild=4), True),
             ('vpred2', {}, dict(nvpred=2), True), ('vpred3', {}, dict(nvpred=3, cn3='0.3d0'), True), ('hnewton', {}, dict(hnewton='3d-4'), True), ('prec1', {}, dict(ngpusphprec=1), True),
             ('fm7', {'SPHGPU_FLAGMOD': '7'}, {}, True), ('fm100', {'SPHGPU_FLAGMOD': '100'}, {}, True), ('dp0', {'SPHGPU_FASTDP': '0'}, {}, True), ('dp1', {'SPHGPU_FASTDP': '1'}, {}, True), ('noahead', {'SPHGPU_NOAHEAD': '1'}, {}, True),
             ('nodtdev', {'SPHGPU_NODTDEV': '1'}, {}, True), ('dtwrong', {'SPHGPU_DTWRONG': '5'}, {}, True), ('split0', {'SPHGPU_TREESPLIT': '0'}, {}, True), ('split1', {'SPHGPU_TREESPLIT': '1'}, {}, True),
             ('relax', {}, dict(nrelax=1, trelax=1.0), True), ('all', {'SPHGPU_TREESPLIT': '1'}, dict(ngravorder=4, treeacc=0.6, ngravrebuild=3, nvpred=3, cn3='0.3d0', hnewton='3d-4', th=3), True),
             ('again', {'STARSMASHER_TREE_HEAVY': '24', 'STARSMASHER_TREE_POOL': '20'}, dict(n=3000, treeacc=0.3, nleafgrav=8, tf=0.3, dtout=0.3), True), ('every4', {}, dict(ngravevery=4), True), ('norate', {'SPHGPU_NORATE': '1'}, dict(ngravevery=4), False), ('noint', {'SPHGPU_NOINT': '1'}, {}, False),
             ('gravfirst', {'SPHGPU_GRAVFIRST': '1'}, dict(ngravevery=1), False), ('point', {}, hole, True), ('block', {}, dict(nblock=1), False), ('ndev2', {'SPHGPU_NDEV': '2'}, {}, False)]
    try:
        for tag, env, kw, some in cases:
            a = go(tag, env, **kw)
            if not star:
                star.append(a[1][-1][1])
            b = go(tag + '_off', dict(env, SPHGPU_NODIRECT='1'), **kw)
            if a[0] != b[0] or a[1] != b[1]:
                raise Fail('%s: the energies or a dump are not those of the run whose results the CPUs put in place' % tag)
            if b[2][0]:
                raise Fail('SPHGPU_NODIRECT=1 did not turn it off')
            if (a[2][0] > 0) != some:
                raise Fail('%s: the device put the results in the arrays of the CPU in %d steps' % (tag, a[2][0]))
            if (a[2][1] > 0) != (tag == 'again'):
                raise Fail('%s: the CPUs made the accelerations again in %d steps' % (tag, a[2][1]))
            out.append('%s: %d (%d again)' % ((tag,) + a[2]) if tag == 'again' else '%s: %d' % (tag, a[2][0]) if some else '%s: none' % tag)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the steps whose results the device put in the arrays of the CPU give the bytes of the others: ' + ', '.join(out)

def t_gpu_state(ctx):
    """The CPU takes the particles of the next step from the device, instead of advancing them itself, and no bit changes.

    When the device has gone on by itself with the right dt, and nothing reads the particles between the end of a step and the smoothing lengths of the next, the CPU makes neither the corrector
    nor the predictor (gi_state in gpusph.f90).  An unrelaxed polytrope is run so and with SPHGPU_NOSTATE=1: the energies, the dumps, the checkpoint and the lines of log0.sph about the particles
    must be the same.  As it is, with 1 and 4 threads, with ngravorder=4, with ngravrebuild, with nvpred=2 and 3 (the accelerations of the last steps are then on the device only, and the CPU takes
    them when it has to make a predictor), with a dump every 7 steps, with a checkpoint (after 1000 steps), with particles left to the CPU (SPHGPU_FLAGMOD), with dt decided by the CPU
    (SPHGPU_NODTDEV) or made wrong now and then by the device (SPHGPU_DTWRONG), with the forces not queued in advance (SPHGPU_NOAHEAD), with the construction of the tree always interrupted
    (SPHGPU_TREESPLIT), in a relaxation, and when each visit of the gravity is made again (STARSMASHER_TREE_HEAVY and STARSMASHER_TREE_POOL).  log0.sph counts the steps: some with the default, none
    with the switch, and none where it cannot be done (no direct results, no integration on the device, gravity found every 4 steps with SPHGPU_NORATE=1, a point particle, block steps, two devices).
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7, nfew=0)
    names_env = ('SPHGPU_NOSTATE', 'SPHGPU_NORATE', 'SPHGPU_NODIRECT', 'SPHGPU_TREESPLIT', 'SPHGPU_FLAGMOD', 'SPHGPU_NDEV', 'SPHGPU_NOAHEAD', 'SPHGPU_NODTDEV', 'SPHGPU_DTWRONG', 'SPHGPU_NOINT',
                 'STARSMASHER_TREE_HEAVY', 'STARSMASHER_TREE_POOL')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star = [], []
    about = re.compile(r' output: end|   system box|               .*< [yz] <|   energies|     Etot|   neighbors|   density|            rhomax|    pressure|              [pu]max|   in energy|   smoothing|'
                       r'              hmax|dts=|indx')
    def go(tag, env, th=None, init=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gst_%s' % tag)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        p, e = run(ctx.exe, d, np=1, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if (f.startswith('out') or f == 'restartrad.sph') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
        m = re.search(r'left to the device (\d+)', log)
        return open(e).read(), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], [x for x in log.split('\n') if about.match(x)], int(m.group(1)) if m else 0
    v3 = dict(nvpred=3, cn3='0.3d0')
    heavy = {'STARSMASHER_TREE_HEAVY': '24', 'STARSMASHER_TREE_POOL': '20'}
    small = dict(n=3000, treeacc=0.3, nleafgrav=8, tf=0.3, dtout=0.3)
    hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
    cases = [('plain', {}, {}, True), ('t1', {}, dict(th=1), True), ('t4', {}, dict(th=4), True), ('order4', {}, dict(ngravorder=4, treeacc=0.6), True), ('rebuild4', {}, dict(ngravrebuild=4), True),
             ('vpred2', {}, dict(nvpred=2), True), ('vpred3', {}, v3, True), ('every7', {}, dict(dtout=-7), True), ('v3every7', {}, dict(v3, dtout=-7), True),
             ('checkpoint', {}, dict(v3, n=1000, tf=14, dtout=7, cn1='0.3d0', ntie=0, nfew=0), True), ('fm7', {'SPHGPU_FLAGMOD': '7'}, {}, True), ('v3fm100', {'SPHGPU_FLAGMOD': '100'}, v3, True),
             ('nodtdev', {'SPHGPU_NODTDEV': '1'}, {}, True), ('dtwrong', {'SPHGPU_DTWRONG': '5'}, {}, True), ('v3dtwrong', {'SPHGPU_DTWRONG': '5'}, v3, True),
             ('v3noahead', {'SPHGPU_NOAHEAD': '1'}, v3, True), ('v3split1', {'SPHGPU_TREESPLIT': '1'}, v3, True), ('relax', {}, dict(nrelax=1, trelax=1.0), True),
             ('v3relax', {}, dict(v3, nrelax=1, trelax=1.0), True),
             ('all', {'SPHGPU_TREESPLIT': '1'}, dict(v3, ngravorder=4, treeacc=0.6, ngravrebuild=3, hnewton='3d-4', ngpusphprec=1, th=3), True),
             ('v3again', heavy, dict(small, ngravevery=1, **v3), False), ('nodirect', {'SPHGPU_NODIRECT': '1'}, v3, False), ('noint', {'SPHGPU_NOINT': '1'}, v3, False), ('every4', {}, dict(v3, ngravevery=4), True), ('norate', {'SPHGPU_NORATE': '1'}, dict(v3, ngravevery=4), False),
             ('point', {}, hole, False), ('block', {}, dict(nblock=1), False), ('ndev2', {'SPHGPU_NDEV': '2'}, {}, False)]
    try:
        for tag, env, kw, some in cases:
            a = go(tag, env, **kw)
            if not star:
                star.append(a[1][-1][1])
            b = go(tag + '_off', dict(env, SPHGPU_NOSTATE='1'), **kw)
            for k, what in enumerate(('energies', 'dumps or the checkpoint', 'lines of log0.sph')):
                if a[k] != b[k]:
                    raise Fail('%s: the %s are not those of the run whose particles the CPU advances' % (tag, what))
            if tag == 'checkpoint' and 'restartrad.sph' not in [x for x, _ in a[1]]:
                raise Fail('checkpoint: no checkpoint was written')
            if b[3]:
                raise Fail('SPHGPU_NOSTATE=1 did not turn it off')
            if (a[3] > 0) != some:
                raise Fail('%s: the CPU took the particles from the device in %d steps' % (tag, a[3]))
            out.append('%s: %s' % (tag, a[3] if some else 'none'))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the steps whose particles the CPU took from the device give the bytes of the others: ' + ', '.join(out)

def t_gpu_devtree(ctx):
    """ngravdevtree=1: the device makes the tree of the gravity itself, from the particles in the order of its curve.

    The nodes are the cells of the curve on which the SPH of the device sorts the particles, not those of the tree that the CPUs make, so the last digits are others.  From one snapshot (a polytrope
    whose particles are moved at random) the accelerations are compared with those of the direct sum: the error must be less than twice the one of the tree of the CPUs, with ngravorder=3 and
    with 4 at a wider angle.  An unrelaxed polytrope must then have the same bytes, energies and dumps, whatever the CPUs do: with 1 and 4 threads, with the gravity started before the forces
    (SPHGPU_GRAVFIRST: the smoothing lengths come from the CPU), without the direct results, the state from the device, the integration there or the forces in advance (SPHGPU_NODIRECT, _NOSTATE,
    _NOINT, _NOAHEAD), with heavy leaves and a pool without room for them (STARSMASHER_TREE_HEAVY, and _POOL, which must not change it), with room for too few nodes, so that the tree is made again (STARSMASHER_TREE_NODES).
    The visits whose stack has room for few entries only (STARSMASHER_TREE_STACK=k: the groups of leaves leave nothing, the leaves are divided, and a particle alone asks for the longer stack) have
    other last digits, and the same bytes as with the longer stack from the first visit on (-k), also when the pool of the heavy leaves has no room in the same call.
    So with ngravorder=3 and 4, with nvpred=3 and the sums in single precision, with particles left to the CPU (SPHGPU_FLAGMOD), with ngravevery=4, in a
    relaxation, and with a point particle.  So with ngravrebuild=k too, which makes the order of the curve, and with it the structure of the tree, every k steps: other bytes than those of k=1 and
    the same energy, whatever the path (with SPHGPU_NOGRAVAHEAD, _NOKEEP, _NOSTART and _DTWRONG too), and log0.sph counts the steps that kept the order; -1 is 16.  A run started from the checkpoint
    gives the last dump of the one that went on, also with k=3, which does not divide the 1000 steps between two of them.  log0.sph counts the trees made by the device: all but
    those of the start, and none with block steps, two devices, the SPH on the CPUs, ngravoverlap=0 or two processes, which have the bytes of ngravdevtree=0 (that is the default) and a
    line that says so.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7)
    names_env = ('SPHGPU_GRAVFIRST', 'SPHGPU_NODIRECT', 'SPHGPU_NOSTATE', 'SPHGPU_NOINT', 'SPHGPU_NOAHEAD', 'SPHGPU_FLAGMOD', 'SPHGPU_NDEV', 'STARSMASHER_TREE_HEAVY', 'STARSMASHER_TREE_POOL',
                 'STARSMASHER_TREE_NODES', 'STARSMASHER_TREE_STACK', 'SPHGPU_NOGRAVAHEAD', 'SPHGPU_NOKEEP', 'SPHGPU_NOSTART', 'SPHGPU_DTWRONG')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star = [], []
    def go(tag, env, th=None, init=None, start=None, np=1, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gdt_%s' % tag)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start)
        p, e = run(ctx.exe, d, np=np, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        m = re.search(r'the device made the tree of (\d+) of the (\d+) visits', open(os.path.join(d, 'log0.sph'), errors='replace').read())
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], (int(m.group(1)), int(m.group(2))) if m else (0, 0), d, p.stdout + p.stderr
    o4 = dict(ngravorder=4, treeacc=0.6)
    fast = dict(o4, nvpred=3, cn3='0.3d0', hnewton='3d-4', ngpusphprec=2)
    hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
    first, few = {'SPHGPU_GRAVFIRST': '1'}, {'STARSMASHER_TREE_NODES': '40'}
    heavy = {'STARSMASHER_TREE_HEAVY': '24'}      # (a leaf that is divided has other last digits than one that is not: these runs are compared with each other)
    small = dict(n=3000, treeacc=0.3, nleafgrav=8, tf=0.3, dtout=0.3)
    short, longer = {'STARSMASHER_TREE_STACK': '32'}, {'STARSMASHER_TREE_STACK': '-32'}
    # a run, and those that must have its bytes: (name, environment, settings)
    groups = [('order3', {}, {}, [('t1', {}, dict(th=1)), ('t4', {}, dict(th=4)), ('first', first, {}), ('nodirect', {'SPHGPU_NODIRECT': '1'}, {}), ('nostate', {'SPHGPU_NOSTATE': '1'}, {}),
                                  ('noint', {'SPHGPU_NOINT': '1'}, {}), ('noahead', {'SPHGPU_NOAHEAD': '1'}, {}), ('few', few, {})]),
              ('order4', {}, o4, [('t1', {}, dict(th=1)), ('first', first, {}), ('few', few, {})]),
              ('fast', {}, fast, [('first', first, {}), ('nostate', {'SPHGPU_NOSTATE': '1'}, {}), ('few', few, {})]),
              ('long', {}, small, [('few', few, {})]),
              # (leaves of 8 particles are more than the room of the first call has places for; of this star one of the 1700 changes if the angle of the tree made again has other last digits)
              ('leaf8', {'STARSMASHER_TREE_NODES': '2000000'}, dict(o4, nleafgrav=8, n=7450, tf=0.1, dtout=0.1), [('few', few, {}), ('plain', {}, {})]),
              ('heavy', heavy, small, [('pool', dict(heavy, STARSMASHER_TREE_POOL='20'), {}), ('few', dict(heavy, **few), {})]),
              ('heavyfast', heavy, dict(fast, **dict(small, n=8000, treeacc=0.35)), [('pool', dict(heavy, STARSMASHER_TREE_POOL='20'), {}), ('few', dict(heavy, **few), {})]),
              ('stack', longer, {}, [('short', short, {}), ('few', dict(longer, **few), {})]),
              ('stackfast', longer, fast, [('short', short, {}), ('fewshort', dict(short, **few), {})]),
              # (only a few particles of this star need more than 136 or 140 entries, in the parts of heavy leaves that find room when the call is made again)
              ('heavystack', dict(heavy, STARSMASHER_TREE_STACK='-136'), dict(small, n=4000), [('pool', dict(heavy, STARSMASHER_TREE_STACK='136', STARSMASHER_TREE_POOL='20'), {})]),
              ('heavystack2', dict(heavy, STARSMASHER_TREE_STACK='-140'), dict(small, n=4000), [('pool', dict(heavy, STARSMASHER_TREE_STACK='140', STARSMASHER_TREE_POOL='20'), {})]),
              ('left', {'SPHGPU_FLAGMOD': '7'}, {}, [('first', dict(first, SPHGPU_FLAGMOD='7'), {}), ('few', dict(few, SPHGPU_FLAGMOD='7'), {})]),
              ('every4', {}, dict(ngravevery=4), [('noint', {'SPHGPU_NOINT': '1'}, {}), ('first', first, {})]),
              ('relax', {}, dict(nrelax=1, trelax=1.0), [('first', first, {})]),
              ('point', {}, hole, [('t1', {}, dict(th=1)), ('first', first, {}), ('few', few, {})]),
              ('hold4', {}, dict(ngravrebuild=4), [('t1', {}, dict(th=1)), ('t4', {}, dict(th=4)), ('first', first, {}), ('nodirect', {'SPHGPU_NODIRECT': '1'}, {}), ('nostate', {'SPHGPU_NOSTATE': '1'}, {}),
                                                   ('noint', {'SPHGPU_NOINT': '1'}, {}), ('noahead', {'SPHGPU_NOAHEAD': '1'}, {}), ('nogravahead', {'SPHGPU_NOGRAVAHEAD': '1'}, {}), ('few', few, {})]),
              ('hold16', {}, dict(fast, ngravrebuild=16), [('auto', {}, dict(ngravrebuild=-1)), ('first', first, {}), ('nostate', {'SPHGPU_NOSTATE': '1'}, {}), ('noint', {'SPHGPU_NOINT': '1'}, {}),
                                                           ('nokeep', {'SPHGPU_NOKEEP': '1'}, {}), ('nostart', {'SPHGPU_NOSTART': '1'}, {}), ('dtwrong', {'SPHGPU_DTWRONG': '5'}, {}), ('few', few, {})]),
              ('holdevery', {}, dict(fast, ngravrebuild=3, ngravevery=4), [('noint', {'SPHGPU_NOINT': '1'}, {}), ('first', first, {}), ('nokeep', {'SPHGPU_NOKEEP': '1'}, {})]),
              ('holdleft', {'SPHGPU_FLAGMOD': '7'}, dict(ngravrebuild=4), [('first', dict(first, SPHGPU_FLAGMOD='7'), {}), ('noint', {'SPHGPU_NOINT': '1', 'SPHGPU_FLAGMOD': '7'}, {})])]
    done = {}
    try:
        # the error against the direct sum, from a snapshot whose particles are not on a lattice
        snap = bytearray(go('start', {}, ngravtree=0, tf='0.012d0', dtout='0.006d0', n=8000)[1][0][1])
        pos, rng = struct.unpack_from('<i', snap, 0)[0] + 8, random.Random(7)
        for i in range(struct.unpack_from('<i', snap, 4)[0]):
            q = struct.unpack_from('<5d', snap, pos + 4)
            struct.pack_into('<3d', snap, pos + 4, *(q[c] + 0.05 * q[4] * rng.uniform(-1, 1) for c in range(3)))
            pos += struct.calcsize(PART_FMT) + 8
        def acc(tag, **kw):
            r = go('acc_' + tag, {}, start=bytes(snap), **dict(dict(tf='0.02d0', dtout=-2, n=8000), **kw))
            return read_dump(os.path.join(r[3], r[1][1][0]), full=True)[1], r[2]
        ref = acc('direct', ngravtree=0)[0]
        def err(a):
            if max(abs(x[c] - y[c]) for x, y in zip(a, ref) for c in (0, 1, 2)) > 1e-5:
                raise Fail('the runs from the snapshot are not at the same state')
            return math.sqrt(sum((x[c] - y[c]) ** 2 for x, y in zip(a, ref) for c in (9, 10, 11)) / len(a))
        for name, kw in (('ngravorder=3 at 0.45', {}), ('4 at 0.60', o4)):
            c, (d, made) = err(acc('cpu%d' % len(out), **kw)[0]), acc('dev%d' % len(out), ngravdevtree=1, **kw)
            if made[0] < 1 or err(d) > 2 * c:
                raise Fail('%s: rms error of the acceleration %.2e with the tree of the device (%d of %d visits), %.2e with that of the CPUs' % ((name, err(d)) + made + (c,)))
            out.append('rms error of the acceleration with %s: %.1e (tree of the CPUs %.1e)' % (name, err(d), c))
        a, b = go('off', {}), go('off0', {}, ngravdevtree=0)
        if a[:2] != b[:2] or a[2][0]:
            raise Fail('ngravdevtree=0 changes the energies or a dump of the default')
        star.append(a[1][-1][1])
        for name, env, kw, others in groups:
            r = done[name] = go(name, env, ngravdevtree=1, **kw)
            if r[2][0] == 0 or r[2][0] < r[2][1] - 2 or 'ngravdevtree=1 needs' in r[4]:      # (the CPUs make those of the start)
                raise Fail('%s: the device made the tree of %d of the %d visits' % ((name,) + r[2]))
            for tag, env2, kw2 in others:
                q = go(name + '_' + tag, env2, ngravdevtree=1, **dict(kw, **kw2))
                if q[0] != r[0] or q[1] != r[1]:
                    raise Fail('%s, %s: the energies or a dump are not those of the run without' % (name, tag))
                if q[2][0] == 0:
                    raise Fail('%s, %s: the device made no tree' % (name, tag))
                if tag == 'pool' and 'the pool of' not in q[4]:
                    raise Fail('%s, %s: the pool was never full' % (name, tag))
                if tag.startswith('few') and 'it is made again' not in q[4]:
                    raise Fail('%s, %s: the tree was not made again' % (name, tag))
                if tag.endswith('short') and 'a visit needed more than 32 entries' not in q[4]:
                    raise Fail('%s, %s: no visit asked for the longer stack' % (name, tag))
            out.append('%s: %d of %d visits, the same bytes with %s' % ((name,) + r[2] + (', '.join(t for t, _, _ in others),)))
        for name, plain in (('stack', 'order3'), ('stackfast', 'fast')):
            if done[name][1] == done[plain][1]:
                raise Fail('%s: every visit had room in the short stack' % name)
        # the order that is held
        for name, plain in (('hold4', 'order3'), ('hold16', 'fast'), ('holdleft', 'left')):
            a, b = done[name], done[plain]
            m = re.search(r'put the particles in the order of the curve: (\d+); steps that kept the order of before \(ngravrebuild\): (\d+)', open(os.path.join(a[3], 'log0.sph'), errors='replace').read())
            drift = max(abs(x[4] - y[4]) for x, y in zip(a[0], b[0])) / abs(b[0][0][4])
            if a[1] == b[1] or not m or int(m.group(2)) < 2 * int(m.group(1)):
                raise Fail('%s: the order was not held (%s)' % (name, m.group(0) if m else 'no line in log0.sph'))
            if abs(len(a[0]) - len(b[0])) > 2 or drift > 5e-5:
                raise Fail('%s: the energy differs from that of ngravrebuild=1 by %.2e of the total (limit 5e-5), rows %d and %d' % (name, drift, len(a[0]), len(b[0])))
            out.append('%s: the order made in %s steps and held in %s, energy within %.1e of that of ngravrebuild=1' % (name, m.group(1), m.group(2), drift))
        for name, env, kw in (('block', {}, dict(nblock=1)), ('ndev2', {'SPHGPU_NDEV': '2'}, {}), ('cpu', {}, dict(ngpusph=0)), ('overlap0', {}, dict(ngravoverlap=0)), ('ranks2', {}, dict(np=2, ngravprocs=1))):
            a, b = go(name, env, ngravdevtree=1, **kw), go(name + '_off', env, **kw)
            if a[:2] != b[:2] or a[2][0]:
                raise Fail('%s: the bytes are not those of ngravdevtree=0, or the device made %d trees' % (name, a[2][0]))
            said = ['ngravdevtree=1 needs' in x for x in (a[4], open(os.path.join(a[3], 'log0.sph'), errors='replace').read())] + ['faster as one process' in a[4]]
            if said != [name != 'ndev2'] * 2 + [name == 'ranks2']:      # (the two devices are those of a switch of the tests, which init does not know)
                raise Fail('%s: the lines that say that the CPUs make the tree are missing, or too many: %s' % (name, said))
            out.append('%s: none, the bytes of ngravdevtree=0' % name)
        for k in (1, 3):
            long = dict(fast, n=1000, tf=14, dtout='1.d30', ngravdevtree=1, ngravrebuild=k)
            a = go('long%d' % k, {}, **long)
            ck = os.path.join(a[3], 'restartrad.sph')
            if not os.path.exists(ck):
                raise Fail('ngravrebuild=%d: the run of %d rows wrote no checkpoint' % (k, len(a[0])))
            b = go('restart%d' % k, {}, start=open(ck, 'rb').read(), **long)
            x, y = a[1][-1][1], b[1][-1][1]
            # (bytes 88..95 of the header are tjumpahead, which nothing reads back: see t_gpu_rebuild)
            if len(x) != len(y) or x[:88] != y[:88] or x[96:] != y[96:]:
                raise Fail('ngravrebuild=%d: the last dump of the run started from the checkpoint is not that of the run that went on' % k)
        out.append('a run started from the checkpoint of step 1000 gives the last dump of the one that went on, with ngravrebuild=1 and 3')
        p, e = run(ctx.exe, ctx.dir('gdt_bad'), np=1, **dict(base, ngravdevtree=2))
        if (os.path.exists(e) and os.path.getsize(e) > 0) or 'ngravdevtree must be 0 or 1' not in p.stdout + p.stderr:
            raise Fail('ngravdevtree=2 was not refused with its message\n%s' % (p.stdout + p.stderr)[-500:])
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return '; '.join(out)

def t_gravity_balance(ctx):
    """ngravbal=1 takes the net force and the net torque that the gravity of a tree leaves away from it: the centre of mass and the angular momentum stay where they are.

    An unrelaxed polytrope that turns and moves is followed for some time with the tree at a wide angle.  The momentum and the angular momentum of the last dump must have changed by less than a
    twentieth of what they change without the option, and the energy must be kept as well.  Each step corrects the gravity with sums over the particles, made on the CPUs (gravbal.f90) or on the
    device (k_gbal) with the same bits: the bytes must not depend on the number of threads nor on who integrates (SPHGPU_NOINT, _NODIRECT, _NOSTATE, _NOKEEP, _GRAVFIRST, _INTCHECK), with
    the tree of the CPUs and with that of the device, in double and in single precision, with a predicted gravity (ngravevery), an order that is held (ngravrebuild), in a relaxation, with
    particles left to the CPU and with a point particle.  A run started from the checkpoint gives the last dump of the one that went on.  ngravbal=0 is the default; the direct sum, block steps and
    several ranks turn it off and say so, and other values are refused.
    """
    exe = ctx.exe or ctx.cpu_exe
    if not exe:
        raise Fail('no executable')
    gpu = not exe.endswith('_cpu_sph')
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2 if gpu else 1, treeacc=0.8, nleafgrav=16, ngpusph=7 if gpu else 0)
    names_env = ('SPHGPU_NOINT', 'SPHGPU_NODIRECT', 'SPHGPU_NOSTATE', 'SPHGPU_NOKEEP', 'SPHGPU_GRAVFIRST', 'SPHGPU_INTCHECK', 'SPHGPU_FLAGMOD')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star = [], []
    def go(tag, env={}, th=None, start=None, init=None, np=1, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gb_%s' % tag)
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        p, e = run(exe, d, np=np, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        return energies(e), [(x, open(os.path.join(d, x), 'rb').read()) for x in f], d
    def log(r):
        return open(os.path.join(r[2], 'log0.sph'), errors='replace').read()
    def moved(r):
        """how much the momentum and the angular momentum have changed from the first dump to the last"""
        v = []
        for f in (r[1][0][0], r[1][-1][0]):
            q = read_dump(os.path.join(r[2], f), full=True)[1]
            v.append([math.fsum(a[3] * a[6 + c] for a in q) for c in range(3)] +
                     [math.fsum(a[3] * (a[(c + 1) % 3] * a[6 + (c + 2) % 3] - a[(c + 2) % 3] * a[6 + (c + 1) % 3]) for a in q) for c in range(3)])
        w = [b - a for a, b in zip(*v)]
        return math.sqrt(sum(x * x for x in w[:3])), math.sqrt(sum(x * x for x in w[3:]))
    try:
        # the star of the snapshot turns about the z axis and moves
        a, b = go('off'), go('off0', ngravbal=0)
        if a[:2] != b[:2]:
            raise Fail('ngravbal=0 changes the energies or a dump of the default')
        star.append(a[1][-1][1])
        snap = bytearray(a[1][0][1])
        pos = struct.unpack_from('<i', snap, 0)[0] + 8
        for i in range(struct.unpack_from('<i', snap, 4)[0]):
            q = struct.unpack_from('<9d', snap, pos + 4)
            struct.pack_into('<3d', snap, pos + 4 + 48, q[6] - 0.5 * q[1] + 0.02, q[7] + 0.5 * q[0] - 0.01, q[8] + 0.01)
            pos += struct.calcsize(PART_FMT) + 8
        turn = dict(start=bytes(snap), tf=3, dtout='0.5d0')
        a, b = go('turn0', **turn), go('turn1', ngravbal=1, **turn)
        (p0, j0), (p1, j1) = moved(a), moved(b)
        if p1 > 0.05 * p0 or j1 > 0.05 * j0:
            raise Fail('the momentum changes by %.2e and the angular momentum by %.2e, without the option by %.2e and %.2e' % (p1, j1, p0, j0))
        d0, d1 = [max(abs(x[4] - r[0][0][4]) for x in r[0]) / abs(r[0][0][4]) for r in (a, b)]
        if d1 > 2 * d0 + 1e-4:
            raise Fail('the energy moves by %.2e of the total, without the option by %.2e' % (d1, d0))
        if 'net torque are taken away' not in log(b):
            raise Fail('log0.sph does not say that the option is on')
        out.append('the momentum changes by %.1e (%.1e without) and the angular momentum by %.1e (%.1e), the energy moves by %.1e (%.1e)' % (p1, p0, j1, j0, d1, d0))
        dev = dict(ngravdevtree=1)
        fast = dict(dev, ngravorder=4, treeacc=0.6, nvpred=3, cn3='0.3d0', hnewton='3d-4', ngpusphprec=2)
        hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
        no = lambda *k: dict(('SPHGPU_' + x, '1') for x in k)
        ways = [('t1', {}, 1), ('t3', {}, 3)]
        host = [('noint', no('NOINT'), None), ('nodirect', no('NODIRECT'), None), ('nostate', no('NOSTATE'), None)]
        # (name, environment, settings, the runs that must have its bytes)
        groups = [('cputree', {}, dict(ngravtree=1), ways)]
        if gpu:
            groups += [('double', {}, {}, ways + host + [('check', no('INTCHECK'), None), ('first', no('GRAVFIRST'), None)]),
                       ('devtree', {}, dev, ways + host),
                       ('fast', {}, fast, ways + host + [('nokeep', no('NOKEEP'), None), ('first', no('GRAVFIRST'), None)]),
                       ('every', {}, dict(ngravevery=4), host),
                       ('fastevery', {}, dict(fast, ngravevery=4, ngravrebuild=3), host + [('nokeep', no('NOKEEP'), None)]),
                       ('relax', {}, dict(nrelax=1, trelax=1.0), host[:1]),
                       ('left', dict(SPHGPU_FLAGMOD='7'), fast, [('noint', dict(no('NOINT'), SPHGPU_FLAGMOD='7'), None)]),
                       ('point', {}, hole, host[:1]), ('pointfast', {}, dict(fast, **hole), host[:1])]
        for name, env, kw, others in groups:
            r = go(name, env, ngravbal=1, **kw)
            for tag, env2, th in others:
                q = go(name + '_' + tag, env2, th, ngravbal=1, **kw)
                if q[:2] != r[:2]:
                    raise Fail('%s, %s: the energies or a dump are not those of the run without' % (name, tag))
            out.append('%s: the same bytes with %s' % (name, ', '.join(o[0] for o in others)))
        long = dict(fast if gpu else {}, n=1000, tf=14, dtout='1.d30', ngravbal=1)
        a = go('long', **long)
        ck = os.path.join(a[2], 'restartrad.sph')
        if not os.path.exists(ck):
            raise Fail('the run of %d rows wrote no checkpoint' % len(a[0]))
        b = go('restart', start=open(ck, 'rb').read(), **long)
        x, y = a[1][-1][1], b[1][-1][1]
        # (bytes 88..95 of the header are tjumpahead, which nothing reads back: see t_gpu_rebuild)
        if len(x) != len(y) or x[:88] != y[:88] or x[96:] != y[96:]:
            raise Fail('the last dump of the run started from the checkpoint is not that of the run that went on')
        out.append('a run started from the checkpoint gives the last dump of the one that went on')
        for name, kw in (('direct', dict(ngravtree=0)), ('block', dict(nblock=1)), ('ranks', dict(np=2))):
            a, b = go(name + '0', tf=0.2, dtout=0.1, **kw), go(name + '1', tf=0.2, dtout=0.1, ngravbal=1, **kw)
            if a[:2] != b[:2] or 'ngravbal=1 is not used with' not in log(b):
                raise Fail('%s: the bytes are not those of ngravbal=0, or log0.sph does not say that the option is off' % name)
        out.append('off, with a line in log0.sph, with the direct sum, block steps and two ranks')
        p, e = run(exe, ctx.dir('gb_bad'), np=1, **dict(base, ngravbal=2))
        if (os.path.exists(e) and os.path.getsize(e) > 0) or 'ngravbal must be 0 or 1' not in p.stdout + p.stderr:
            raise Fail('ngravbal=2 was not refused with its message\n%s' % (p.stdout + p.stderr)[-500:])
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return '; '.join(out)

def t_gpu_keep(ctx):
    """The particles stay on the device from one step to the next, and the CPU gets from it only the sums that it writes.

    With the tree of the gravity made by the device (ngravdevtree=1) and the sums of the forces in single precision (ngpusphprec>0) nothing on the CPU reads the particles in most steps: they are
    copied only when they are wanted, and the device makes the sums of enout (Keep in sph_gpu.cu, gi_enout in gpusph.f90).  An unrelaxed polytrope is run so and with SPHGPU_NOKEEP=1: the dumps
    and the checkpoint must be the same bytes, and the numbers of the energy file and of log0.sph the same but for the last digit of a sum, which the CPU adds in another order.  Each case is run again
    with SPHGPU_KEEPCHECK=1, which fills the arrays that the CPU is not to read with NaN (the bytes must be the same again), and with 2, which makes the CPU find the same sums and stop if they
    differ.  The cases: as it is, with 1 and 4 threads, with ngravorder=3 and nvpred=1, with ngpusphprec=1, with a dump every 7 steps, with a checkpoint, in a relaxation, with particles left to the
    CPU (SPHGPU_FLAGMOD), also when a solve finds no room for its lists and is made again (SPHGPU_NOROOM), which must change no byte, with dt decided by the CPU (SPHGPU_NODTDEV) or made wrong now and then by the device (SPHGPU_DTWRONG), with a tree that has to be made again (STARSMASHER_TREE_NODES), with a
    pool without room (STARSMASHER_TREE_POOL), without the gravity or the forces queued in advance (SPHGPU_NOGRAVAHEAD, SPHGPU_NOAHEAD), with a floor of the smoothing lengths (hfloor), and with a gravity that is predicted in most
    steps (ngravevery), which must have the bytes of SPHGPU_NORATE=1 too.  The end of the step in several kernels (SPHGPU_NOENDONE), div v and curl v made after the smoothing lengths (SPHGPU_NOOWNEARLY)
    and the sort of the terms not queued in advance (SPHGPU_NOSORTAHEAD) change no byte either; with the kernel from tables, not from its formulas (SPHGPU_NOFORM), only the last digits are others.  A
    run started from the checkpoint gives the last dump of the one that went on.  log0.sph counts the steps: most of them in the plain case, and none where it cannot be done (forces in double precision, the tree of the CPUs, no state from the device, SPHGPU_NORATE=1 with ngravevery, a point particle, block steps, two devices).
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    fast = dict(ngravorder=4, treeacc=0.6, nvpred=3, cn3='0.3d0', hnewton='3d-4', ngpusphprec=2)
    base = dict(POLY, nrelax=0, tf=1, dtout=0.5, n=4000, ngravtree=2, nleafgrav=24, ngpusph=7, ngravdevtree=1, nfew=0, **fast)
    names_env = ('SPHGPU_NOKEEP', 'SPHGPU_KEEPCHECK', 'SPHGPU_NORATE', 'SPHGPU_NOSTATE', 'SPHGPU_NODIRECT', 'SPHGPU_FLAGMOD', 'SPHGPU_NDEV', 'SPHGPU_NOAHEAD', 'SPHGPU_NODTDEV', 'SPHGPU_DTWRONG', 'SPHGPU_NOINT',
                 'SPHGPU_NOGRAVAHEAD', 'STARSMASHER_TREE_NODES', 'STARSMASHER_TREE_HEAVY', 'STARSMASHER_TREE_POOL', 'SPHGPU_NOENDONE', 'SPHGPU_NOOWNEARLY', 'SPHGPU_NOSORTAHEAD', 'SPHGPU_NOFORM', 'SPHGPU_NOROOM')
    saved = {k: os.environ.get(k) for k in names_env}
    out, star, seen = [], [], {}
    about = re.compile(r' output: end|   system box|               .*< [yz] <|   energies|     Etot|   neighbors|   density|            rhomax|    pressure|              [pu]max|   in energy|   smoothing|'
                       r'              hmax|dts=|indx')
    def go(tag, env, th=None, init=None, start=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('gkp_%s' % tag)
        if init:
            open(os.path.join(d, 'star.sph'), 'wb').write(star[0])
            kw['init'] = init
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start)
        p, e = run(ctx.exe, d, np=1, threads=th, **dict(base, **kw))
        f = sorted(f for f in os.listdir(d) if (f.startswith('out') or f == 'restartrad.sph') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
        m = re.search(r'steps whose particles stayed there (\d+), copied to the CPU after all in (\d+)', log)
        words = [x.replace('=', '= ').split() for x in open(e).read().split('\n') + [x for x in log.split('\n') if about.match(x)]]
        return words, [(x, open(os.path.join(d, x), 'rb').read()) for x in f], (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    number = re.compile(r'[-+]?\d*\.\d+(E[-+]?\d+)?$')
    def same_words(a, b, tag):
        # as printed, or the same but for a unit of the last digit
        if len(a) != len(b):
            raise Fail('%s: %d lines of the energies and of log0.sph, %d without' % (tag, len(a), len(b)))
        worst = 0
        for x, y in zip(a, b):
            if x == y:
                continue
            if len(x) != len(y):
                raise Fail('%s: a line of the energies or of log0.sph is another one: %s, %s' % (tag, ' '.join(x), ' '.join(y)))
            for v, w in zip(x, y):
                if v != w:
                    if not (number.match(v) and number.match(w)):
                        raise Fail('%s: %s became %s in a line of the energies or of log0.sph: %s' % (tag, w, v, ' '.join(x)))
                    close_digits(v, w, 1, tag)
                    worst += 1
        return worst
    slow = dict(ngravorder=3, treeacc=0.45, nvpred=1, cn3='0.1d0', hnewton='0d0', ngpusphprec=1)
    hole = dict(init="'hyp'", startfile1="'star.sph'", mbh='2d-1', e0='1d0', rp='0.3d0', sep0='0.6d0', tf=0.2, dtout=0.1)
    small = dict(n=3000, treeacc=0.3, nleafgrav=8, tf=0.3, dtout=0.3)
    cases = [('plain', {}, {}), ('t1', {}, dict(th=1)), ('t4', {}, dict(th=4)), ('slow', {}, slow), ('prec1', {}, dict(ngpusphprec=1)), ('every7', {}, dict(dtout=-7)),
             ('relax', {}, dict(nrelax=1, trelax=1.0)), ('fm7', {'SPHGPU_FLAGMOD': '7'}, {}), ('fm1000', {'SPHGPU_FLAGMOD': '1000'}, {}),
             ('fm1000_noroom', {'SPHGPU_FLAGMOD': '1000', 'SPHGPU_NOROOM': '9'}, {}), ('nodtdev', {'SPHGPU_NODTDEV': '1'}, {}),
             ('dtwrong', {'SPHGPU_DTWRONG': '5'}, {}), ('nodes', {'STARSMASHER_TREE_NODES': '40'}, {}), ('pool', {'STARSMASHER_TREE_HEAVY': '24', 'STARSMASHER_TREE_POOL': '20'}, small),
             ('nogravahead', {'SPHGPU_NOGRAVAHEAD': '1'}, {}), ('noahead', {'SPHGPU_NOAHEAD': '1'}, {}), ('floor', {}, dict(hfloor='4d-3')),
             ('every4', {}, dict(ngravevery=4)), ('rate8', {}, dict(ngravevery=8, gravevtol='1d-2', cn1='0.15d0')), ('every4_fm1000', {'SPHGPU_FLAGMOD': '1000'}, dict(ngravevery=4)),
             ('every4_fm1000_noroom', {'SPHGPU_FLAGMOD': '1000', 'SPHGPU_NOROOM': '30'}, dict(ngravevery=4)),
             ('every4_dtwrong', {'SPHGPU_DTWRONG': '5'}, dict(ngravevery=4)), ('every4_nodes', {'STARSMASHER_TREE_NODES': '40'}, dict(ngravevery=4)),
             ('every4_relax', {}, dict(ngravevery=4, nrelax=1, trelax=1.0)), ('every4_slow', {}, dict(slow, ngravevery=4)),
             ('checkpoint', {}, dict(n=1000, tf=14, dtout='1.d30', cn1='0.3d0', ntie=0, nfew=0)), ('every4_checkpoint', {}, dict(n=1000, tf=14, dtout='1.d30', ngravevery=4, cn1='0.3d0', ntie=0, nfew=0))]
    none = [('double', {}, dict(ngpusphprec=0)), ('cputree', {}, dict(ngravdevtree=0)), ('nostate', {'SPHGPU_NOSTATE': '1'}, {}), ('nodirect', {'SPHGPU_NODIRECT': '1'}, {}), ('noint', {'SPHGPU_NOINT': '1'}, {}),
            ('norate', {'SPHGPU_NORATE': '1'}, dict(ngravevery=4)), ('point', {}, hole), ('block', {}, dict(nblock=1)), ('ndev2', {'SPHGPU_NDEV': '2'}, {})]
    try:
        for tag, kw in (('plain', {}), ('every4', dict(ngravevery=4))):
            a = go(tag + '_as_is', {}, **kw)
            for v in ('NOENDONE', 'NOOWNEARLY', 'NOSORTAHEAD'):
                b = go(tag + '_' + v.lower(), {'SPHGPU_' + v: '1'}, **kw)
                if b[1] != a[1]:
                    raise Fail('%s: SPHGPU_%s=1 changes a dump' % (tag, v))
                same_words(b[0], a[0], tag + ' ' + v)
            out.append('%s: the same bytes with SPHGPU_NOENDONE, _NOOWNEARLY and _NOSORTAHEAD' % tag)
        # the kernel from its formulas and from tables: the particles after one step.  (Not the energies of a run: a change of 1e-7 in alpha already moves those by 2e-5 to t=1.)
        x, y = [one_step(ctx, 'gkp_' + t, ctx.exe, env=e, **dict(base, tf='0.005d0')) for t, e in (('form', {}), ('noform', {'SPHGPU_NOFORM': '1'}))]
        off = step_off(x[1], y[1])
        if x[0] == y[0] or max(off) > 1e-5:
            raise Fail('one step with SPHGPU_NOFORM=1: h, rho, the acceleration and du/dt differ by %.1e, %.1e, %.1e and %.1e (limit 1e-5; not 0 all of them)' % tuple(off))
        out.append('after one step the kernel from tables changes h, rho, the acceleration and du/dt by %.1e, %.1e, %.1e and %.1e' % tuple(off))
        for tag, env, kw in cases:
            a, b = go(tag, env, **kw), go(tag + '_off', dict(env, SPHGPU_NOKEEP='1'), **kw)
            if not star:
                star.append(a[1][-1][1])
            if b[2][0]:
                raise Fail('SPHGPU_NOKEEP=1 did not turn it off')
            if a[1] != b[1]:
                raise Fail('%s: the dumps or the checkpoint are not those of the run whose particles are copied at every step' % tag)
            digits = same_words(a[0], b[0], tag)
            seen[tag] = a[1]
            if tag.endswith('_noroom') and a[1] != seen[tag[:-7]]:
                raise Fail('%s: a solve made again because its lists had no room changes a dump or the checkpoint' % tag)
            if tag not in ('fm7', 'nodtdev', 'nodes', 'every4_nodes') and a[2][0] == 0:
                raise Fail('%s: no step stayed on the device' % tag)
            for v in '12':
                q = go(tag + '_check' + v, dict(env, SPHGPU_KEEPCHECK=v), **kw)
                if q[1] != a[1] or (v == '1' and q[0] != a[0]):
                    raise Fail('%s: SPHGPU_KEEPCHECK=%s changes the energies or a dump' % (tag, v))
            out.append('%s: %d steps, copied in %d, %d numbers with another last digit' % ((tag,) + a[2] + (digits,)))
            if tag == 'plain':
                rows = sum(1 for x in a[0] if x[:3] == ['output:', 'end', 'of'])
                if a[2][0] < 0.8 * rows or a[2][1] > 0.1 * rows:
                    raise Fail('plain: only %d of the %d steps stayed on the device, and %d were copied' % (a[2][0], rows, a[2][1]))
            if tag.startswith('every4') or tag == 'rate8':
                q = go(tag + '_norate', dict(env, SPHGPU_NORATE='1'), **kw)
                if q[1] != a[1]:
                    raise Fail('%s: the dumps are not those of the run whose steps go through the CPU (SPHGPU_NORATE=1)' % tag)
            if tag.endswith('checkpoint'):
                ck = [y for x, y in a[1] if x == 'restartrad.sph']
                if not ck:
                    raise Fail('checkpoint: no checkpoint was written')
                q = go(tag + '_restart', env, start=ck[0], **kw)
                x, y = [[y for x, y in r[1] if x.startswith('out')][-1] for r in (a, q)]
                # (bytes 88..95 of the header are tjumpahead, which nothing reads back: see t_gpu_rebuild)
                if len(x) != len(y) or x[:88] != y[:88] or x[96:] != y[96:]:
                    raise Fail('the last dump of the run started from the checkpoint is not that of the run that went on')
        for tag, env, kw in none:
            a, b = go(tag, env, **kw), go(tag + '_off', dict(env, SPHGPU_NOKEEP='1'), **kw)
            if a[2][0]:
                raise Fail('%s: %d steps stayed on the device' % (tag, a[2][0]))
            # (the device can make the sums of enout even so: the last digit of one of them)
            if a[1] != b[1]:
                raise Fail('%s: SPHGPU_NOKEEP=1 changes a dump' % tag)
            same_words(a[0], b[0], tag)
        out.append('none with ' + ', '.join(t for t, _, _ in none))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return '; '.join(out)

def t_gpu_files(ctx):
    """The snapshots of a run whose particles stay on the device are made from what the device holds, which goes on with the next step meanwhile.

    The CPU used to end the step of every snapshot.  Now it does so only where it must (a checkpoint, the end of the run, a column file of a relaxation), and with SPHGPU_NOFILE=1.  Every case is run both ways: all the files
    and the energies must be the same bytes; again with SPHGPU_KEEPCHECK=1, which fills with NaN what the CPU is not to read.  The cases: a snapshot every 0.1 of time and every 3 steps, light and hot particles, tied to
    their neighbours (ntie) or not, a gravity predicted in most steps, the settings of before, a relaxation, checkpoints, dt decided by the CPU or made wrong now and then by the device, particles left to the CPU,
    forces not made in advance, an error of the device, and double precision, where the particles do not stay.  A run that starts from one of the snapshots goes on as one that starts from that of the other way.  With
    short steps for the few (nfew) a snapshot does not change the run: the energies are those of a run without snapshots; and the first snapshot is the one that the CPU makes of the same step.  Where the CPU has to end the
    step though the device has begun a long one (SPHGPU_NOFILE=2, SPHGPU_SLOWDRAIN=1) nothing of that one may be left: the files and the energies are those of SPHGPU_NOFILE=1, also with any of the streams of the device
    late (late_streams.cpp): the short steps write over div v, which may be on its way to the CPU still.  With HDF5 in the build
    the out*.h5 of the two ways (nhdf5=2, and the light ones of nhdf5=3 where the code has them) must hold the same numbers.
    The entropy in energy0.sph, which is only printed, may differ by a unit of its last digit: the device adds it up in single precision and the CPU in double, and which of them does it in a step depends on the way.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    star = dict(POLY, n=3000, nrelax=0, starmass='1.d0', starradius='1.d0', nnopt=23, nvpred=3, ngpusph=0, ngravtree=1, treeacc=0.45, nleafgrav=24, cn3='0.3d0')
    fast = dict(ngpusph=7, ngravtree=2, ngpusphprec=2, ngravdevtree=1, nheatbal=1, cnsteep='0.6d0', cn1='0.4d0', cn3='0.6d0', ngravorder=4, treeacc=0.6, hnewton='3d-4', nkernel=2, nfew=0)
    go = star_runs(ctx, 'files', star, 'particles make shorter steps')
    def ok(tag, q):
        if q[0].returncode or not q[1]:
            raise Fail('%s: return code %d\n%s' % (tag, q[0].returncode, (q[0].stdout + q[0].stderr)[-600:]))
        d = os.path.join(ctx.base, 'files_' + tag)
        m = re.search(r'snapshots made from what the device held (\d+)', q[4])
        return q, {f: open(os.path.join(d, f), 'rb').read() for f in sorted(os.listdir(d)) if re.match(r'((out|col|energy)\d+|restartrad)\.sph$', f)}, int(m.group(1)) if m else 0
    def same(tag, a, b):
        if sorted(a) != sorted(b):
            raise Fail('%s: the files are %s and %s' % (tag, ' '.join(sorted(a)), ' '.join(sorted(b))))
        for f in a:
            if a[f] != b[f]:
                v, w = ([l.split() for l in q[f].decode().split('\n')] if f == 'energy0.sph' else [q[f]] for q in (a, b))
                if f == 'energy0.sph' and [x[:5] + x[6:] for x in v] == [x[:5] + x[6:] for x in w]:
                    for x, y in zip(v, w):
                        if x != y:
                            close_digits(x[5], y[5], 1, '%s: the entropy at t=%s' % (tag, x[0]))
                    continue
                k = [i for i, (x, y) in enumerate(zip(a[f], b[f])) if x != y]
                raise Fail('%s: %s is another one (%d and %d bytes, %d of them others, the first at %s)' % (tag, f, len(a[f]), len(b[f]), len(k), k[:1]))
    first = ok('star', go('star', tf='3.d0', dtout='3.d0', nkernel=2))[0][2][-1]
    ball = dict(start=(first, 0.4, 100.0, 300.0, 0.15), first=1e-6)
    out, often = [], dict(fast, tf='5.d0', dtout='0.1d0')
    for tag, env, kw, how in [('often', {}, {}, {}), ('steps', {}, dict(dtout=-3), {}), ('tied', {}, dict(ntie=256, tf='3.6d0', dtout='0.02d0'), ball), ('hot', {}, dict(tf='3.2d0', dtout='0.02d0'), ball),
                              ('every3', {}, dict(ngravevery=3, gravevtol='1.d-3', ngravbal=1), {}), ('old', {}, dict(nheatbal=0, nvpred=1, cn1='0.3d0', cn3='0.1d0', ngpusphprec=1), {}),
                              ('relax', {}, dict(nrelax=1, trelax=1.0), {}), ('checkpoint', {}, dict(cn1='0.03d0', cn3='0.03d0', tf='7.d0'), {}), ('nodtdev', {'SPHGPU_NODTDEV': '1'}, {}, {}),
                              ('dtwrong', {'SPHGPU_DTWRONG': '5'}, {}, {}), ('left', {'SPHGPU_FLAGMOD': '1000'}, {}, {}), ('noahead', {'SPHGPU_NOAHEAD': '1'}, {}, {}), ('error', {'SPHGPU_ERROR': '9'}, {}, {}),
                              ('double', {}, dict(ngpusphprec=0), {})]:
        kw = dict(often, **dict(how or dict(copy=first), **kw))
        (q, a, m), (r, b, k), (_, c, _) = (ok(tag + v, go(tag + v, env=dict(env, **e), **kw)) for v, e in (('', {}), ('_cpu', {'SPHGPU_NOFILE': '1'}), ('_nan', {'SPHGPU_KEEPCHECK': '1'})))
        same(tag, a, b)
        same(tag + ', SPHGPU_KEEPCHECK=1', c, a)
        files = sum(1 for f in a if f.startswith('out'))
        if k or files < 5 or (tag == 'double' and m) or (tag in ('often', 'steps', 'hot', 'tied', 'every3', 'old', 'dtwrong', 'checkpoint') and 2 * m < files):
            raise Fail('%s: %d of the %d files made from what the device held, %d with SPHGPU_NOFILE=1' % (tag, m, files, k))
        if tag == 'tied' and 'go with their neighbours' not in q[4]:
            raise Fail('tied: no particle was')
        if tag == 'checkpoint' and read_dump(os.path.join(ctx.base, 'files_checkpoint', 'restartrad.sph'))[0] <= read_dump(first)[0]:
            raise Fail('checkpoint: none was written in %d steps' % len(q[1]))
        out.append('%s %d of %d' % (tag, m, files))
        if tag == 'often':
            same('a run that starts from a snapshot', *(ok('again%d' % i, go('again%d' % i, copy=v[2][-3], **dict(often, dtout='0.05d0')))[1] for i, v in enumerate((q, r))))
    # short steps for the few
    few = dict(ball, **dict(fast, nfew=64, ngravevery=3, gravevtol='1.d-3', ngravbal=1, tf='4.d0'))
    q = {tag: ok('few_' + tag, go('few_' + tag, env=env, **dict(few, dtout=d))) for tag, d, env in (('none', '1.d30', {}), ('some', -2, {}), ('nan', -2, {'SPHGPU_KEEPCHECK': '1'}),
                                                                                                    ('nolead', -2, {'SPHGPU_NOFEWLEAD': '1'}), ('cpu', -2, {'SPHGPU_NOFILE': '1'}), ('far', '0.2d0', {}))}
    files = len(q['some'][0][2])
    if not (q['some'][0][5] and files >= 15 and 2 * q['some'][2] >= files):
        raise Fail('nfew: %d steps with short ones, %d of the %d files made from what the device held' % (q['some'][0][5], q['some'][2], files))
    same('nfew, SPHGPU_KEEPCHECK=1', q['nan'][1], q['some'][1])
    for tag, env in (('SPHGPU_NOFILE=2', {'SPHGPU_NOFILE': '2'}), ('SPHGPU_NOFILE=2, SPHGPU_KEEPCHECK=1', {'SPHGPU_NOFILE': '2', 'SPHGPU_KEEPCHECK': '1'}), ('SPHGPU_SLOWDRAIN=1', {'SPHGPU_SLOWDRAIN': '1'})):
        r = ok('few_back', go('few_back', env=env, **dict(few, dtout=-2)))
        same('nfew, %s: the CPU ends the steps of the files after the device has begun long ones' % tag, r[1], q['cpu'][1])
        if r[2]:
            raise Fail('nfew, %s: %d files made from what the device held' % (tag, r[2]))
    lib, nlate = late_library(ctx, 'files_lib'), 0
    for ref, slow in (('cpu', {'SPHGPU_SLOWDRAIN': '1'}), ('some', {})) if lib else ():
        env = dict(slow, LD_PRELOAD=lib, LATE_US='4000', LATE_STREAMS='none')
        m = re.search(r'^late_streams: (\d+) kernels;(.*)$', go('few_late', env=env, **dict(few, dtout=-2))[0].stderr, re.M)
        for s in [c.split(':')[0] for c in m.group(2).split() if not c.endswith(':0')] if m and int(m.group(1)) > 0 else []:
            r = ok('few_late', go('few_late', env=dict(env, LATE_STREAMS=s, LATE_SEED=s), **dict(few, dtout=-2)))
            same('nfew%s, with the stream %s late' % (', SPHGPU_SLOWDRAIN=1' if slow else '', s), r[1], q[ref][1])
            nlate += 1
    same('nfew, SPHGPU_NOFEWLEAD=1', q['nolead'][1], q['some'][1])
    for v in ('some', 'far'):
        same('nfew: the energies of the run with snapshots (%s) and of the one without' % v, *({'energy0.sph': q[w][1]['energy0.sph']} for w in (v, 'none')))
    far = [f for f in q['far'][0][2] if 0.2 * int(re.search(r'(\d+)\.sph', f).group(1)) > read_dump(first)[0]]      # (without those that were due before the start)
    if len(far) != 5 or q['far'][2] < 3:
        raise Fail('nfew: %d files 0.2 apart, %d snapshots made from what the device held' % (len(far), q['far'][2]))
    out.append('nfew %d of %d, with the energies of a run without files (%d steps, %d if the CPU ends those of the files)' % (q['some'][2], files, len(q['some'][0][1]), len(q['cpu'][0][1])))
    x, y = (ok('few_one%d' % i, go('few_one%d' % i, env=e, **dict(few, dtout=-20))) for i, e in enumerate(({}, {'SPHGPU_NOFILE': '1'})))
    (ta, a), (tb, b) = (read_dump(v[0][2][0], full=True) for v in (x, y))
    size = [max(abs(v[c]) for v in b) or 1.0 for c in range(16)]
    worst = [max(abs(v[c] - w[c]) for v, w in zip(a, b)) / size[c] for c in range(16)]
    if ta != tb or max(worst) > 1e-13:
        raise Fail('nfew: the first snapshot (t=%r) is not the one of the CPU (t=%r): the columns differ by %s of their largest value' % (ta, tb, ' '.join('%.0e' % v for v in worst)))
    out.append('and the first one is that of the CPU (%.0e)' % max(worst))
    out.append('the same files with a stream late, in %d runs' % nlate if nlate else 'the streams could not be made late')
    # the files in HDF5, if the build has it: whole ones, and the light ones where the code knows them
    for h in (2, 3):
        q = go('h5%d' % h, copy=first, nhdf5=h, **often)
        if re.search('needs a build with make HDF5=1|nhdf5 must be', q[0].stdout + q[0].stderr):
            continue
        sys.path.insert(0, os.path.join(ROOT, 'parallel_bleeding_edge', 'bin'))
        import StSm_snapshot as ss
        r = go('h5%d_cpu' % h, copy=first, nhdf5=h, env={'SPHGPU_NOFILE': '1'}, **often)
        f, g = (sorted(glob.glob(os.path.join(ctx.base, 'files_h5%d%s' % (h, v), 'out*.h5'))) for v in ('', '_cpu'))
        if q[0].returncode or r[0].returncode or len(f) < 10 or len(f) != len(g) or 'made from what the device held' not in q[4]:
            raise Fail('nhdf5=%d: return codes %d and %d, %d and %d files' % (h, q[0].returncode, r[0].returncode, len(f), len(g)))
        for a, b in zip(f, g):
            _, bad, badh = ss.compare(a, b)
            if bad or badh:
                raise Fail('nhdf5=%d: %s holds other numbers: columns %s, header entries %s' % (h, os.path.basename(a), bad, badh))
        out.append('%d files of nhdf5=%d' % (len(f), h))
    return '; '.join(out)

def t_gpu_error(ctx):
    """An error of the GPU in the middle of a run: the CPUs go on with the SPH, and the run ends as it would have.

    SPHGPU_ERROR=40 makes the 40th call of the forces end with an error, like the one of a device without memory, and -40 the 40th call of the smoothing lengths.  An unrelaxed polytrope is run so with
    ngpusph=7, with the tree of the gravity made by the device too (ngravdevtree=1), with single precision and the particles that stay on the device (ngpusphprec=2), without them (SPHGPU_NOKEEP=1), with a
    gravity that is predicted in most steps (ngravevery=4), and with a room for the lists that had to grow (SPHGPU_MANYROOM).  log0.sph must say that the CPUs have taken over, and the steps, the
    energies and the last positions must be those of the run without the error, but for the rounding: the gravity too is that of the particles of each step.
    SPHGPU_LATEERROR=40 makes the error come when the GPU has already gone on with the next step.  The neighbour lists of this one are lost then, and the run must stop and say so.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1, dtout=1, n=4000, ngravtree=2, nleafgrav=24, ngpusph=7)
    fast = dict(ngravdevtree=1, ngravorder=4, treeacc=0.6, nvpred=3, cn3='0.3d0', hnewton='3d-4', ngpusphprec=2)
    names_env = ('SPHGPU_ERROR', 'SPHGPU_LATEERROR', 'SPHGPU_NOKEEP', 'SPHGPU_MANYROOM')
    saved = {k: os.environ.get(k) for k in names_env}
    def go(tag, env, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('ger_' + tag)
        p, e = run(ctx.exe, d, np=1, **dict(base, **kw))
        if 'SPHGPU_LATEERROR' in env:
            return p
        f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
        if p.returncode != 0 or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        return energies(e), read_dump(os.path.join(d, f[-1]))[1], open(os.path.join(d, 'log0.sph'), errors='replace').read()
    out = []
    try:
        for tag, env, kw in (('double', {}, {}), ('devtree', {}, dict(ngravdevtree=1)), ('fast', {}, fast), ('fast_nokeep', {'SPHGPU_NOKEEP': '1'}, fast), ('fast_every4', {}, dict(fast, ngravevery=4)),
                             ('fast_room', {'SPHGPU_MANYROOM': '30'}, fast)):
            a = go(tag, env, **kw)
            for name, k, what in (('forces', 40, 'the pair sums (forces)'), ('smoothing lengths', -40, 'h, rho and neighbour lists')):
                b = go('%s_%s' % (tag, name[:6]), dict(env, SPHGPU_ERROR=str(k)), **kw)
                if not any('error of CUDA' in l for l in b[2].split('\n')):
                    raise Fail('%s: log0.sph does not say that the GPU had an error in the %s' % (tag, name))
                de = max(abs(x[4] - y[4]) for x, y in zip(a[0], b[0])) / abs(a[0][0][4])
                dx = max(abs(v - w) for p, q in zip(a[1], b[1]) for v, w in zip(p[:3], q[:3]))
                if abs(len(a[0]) - len(b[0])) > 1 or de > 3e-4 or dx > 1e-2:
                    raise Fail('%s, an error in the %s: %d steps instead of %d, energies within %.1e (limit 3e-4), positions within %.1e (limit 1e-2)' % (tag, name, len(b[0]), len(a[0]), de, dx))
                out.append('%s, %s: energies within %.1e, positions within %.1e' % (tag, name, de, dx))
        for tag, kw in (('double', {}), ('fast', fast)):
            p = go(tag + '_late', {'SPHGPU_LATEERROR': '40'}, **kw)
            if p.returncode == 0 or 'the neighbour lists are not on the GPU either' not in p.stdout + p.stderr:
                raise Fail('%s, an error after the GPU has gone on: return code %d instead of a stop with a message\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        out.append('with an error after the next step has begun the run stops')
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the CPUs go on after an error of the GPU: ' + '; '.join(out)

def t_gpu_alone(ctx):
    """A step that stays on the GPU does not call the threads of the CPU.

    With the fastest settings the CPU has next to nothing to do in such a step.  A parallel region there costs little on a free machine; where other programs use the same processors it ends when the
    last thread has had its turn, and with some of them in every step a run took up to 30 times longer.  count_teams.cpp is compiled and loaded before the program (LD_PRELOAD) and counts the regions
    of more than one thread.  A star left to itself (with the short steps of a few particles, and with ntie in their place) and one that relaxes are run twice, the second time for longer: the steps in
    more must have next to none of them.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    cxx = shutil.which(os.environ.get('CXX', 'g++'))
    if not cxx:
        raise Skip('no C++ compiler')
    lib = os.path.join(ctx.dir('gal_lib'), 'count_teams.so')
    q = sh([cxx, '-std=c++11', '-shared', '-fPIC', '-O1', '-o', lib, os.path.join(ROOT, 'tests', 'count_teams.cpp'), '-ldl'], check=False)
    if q.returncode != 0:
        raise Skip('count_teams.cpp does not compile here: ' + (q.stderr or q.stdout)[-300:])
    exe = os.path.join(ctx.dir('gal_exe'), 'count_gpu_sph')
    open(exe, 'w').write('#!/bin/sh\nLD_PRELOAD="%s" exec "%s"\n' % (lib, os.path.abspath(ctx.exe)))
    os.chmod(exe, 0o755)
    base, out = dict(POLY, n=4000, dtout='1.d30', starmass='1.d0', starradius='1.d0', nfast=1), []
    for tag, kw in (('few', dict(nrelax=0, nfew=64)), ('ntie', dict(nrelax=0, nfew=0)), ('relax', dict(nrelax=1, trelax='1.d0', treloff='100.d0'))):
        r = []
        for tf in ('1.d0', '9.d0'):
            p, e = run(exe, ctx.dir('gal_%s_%s' % (tag, tf[0])), np=1, threads=4, **dict(base, tf=tf, **kw))
            m = re.search(r'^count_teams: (\d+)$', p.stderr, re.M)
            if p.returncode != 0:
                raise Fail('%s: return code %d\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
            if not m or int(m.group(1)) == 0:
                raise Skip('the parallel regions of this executable cannot be counted (no OpenMP, or another library for it?)')
            r.append((len(energies(e)), int(m.group(1))))
        steps, teams = r[1][0] - r[0][0], r[1][1] - r[0][1]
        if steps < 50:
            raise Fail('%s: only %d steps' % (tag, steps))
        if teams > 0.1 * steps:
            raise Fail('%s: %d parallel regions in %d steps that should have none' % (tag, teams, steps))
        out.append('%s: %d in %d steps' % (tag, teams, steps))
    return 'regions of more than one thread: ' + ', '.join(out)

def t_gpu_late(ctx):
    """The results do not depend on which stream of the GPU is the faster.

    late_streams.cpp is compiled and loaded before the program (LD_PRELOAD): it makes a stream of the GPU late, with a function that sleeps before some of its kernels and copies.  Where a wait for
    another stream is missing the results then have other bits, or the GPU stops with an error or never; without this it may happen once in very many runs.  An unrelaxed polytrope is run with the SPH in double
    precision, so again as on a GPU with fast double precision (SPHGPU_FASTDP=1) and in single precision, both with particles left to the CPU (SPHGPU_FLAGMOD), and with all the options for one GPU,
    with the gravity in every step and in one of four, with particles left to the CPU and solves made again (SPHGPU_NOROOM), and with a first tree of the gravity that does not fit and is made again
    (STARSMASHER_TREE_NODES): that gravity is the CPU's, which gives it back to the GPU for the steps that predict it, and the copy must be over before it is read.  Each of these is run with each of its
    streams late, and with all: the dumps, the checkpoint and the energies must be the bytes of the run without delays.
    With particles left to the CPU the sort of the terms of the forces is queued before their keys are known, and is not used: it must end before the keys change, or it writes out of its arrays.
    This is seen when they would change between its count and its passes, so in these runs the passes are also made late (LATE_KERNEL); and with 8190 particles, 254 more than a multiple of 256: the
    entries without a key are then nearly the last ones of the first pass, which takes 8 bits, and those in excess reach beyond the end.
    """
    if not ctx.exe:
        raise Fail('no GPU executable')
    cxx = shutil.which(os.environ.get('CXX', 'g++'))
    if not cxx:
        raise Skip('no C++ compiler')
    lib = os.path.join(ctx.dir('glt_lib'), 'late_streams.so')
    q = sh([cxx, '-std=c++11', '-shared', '-fPIC', '-O1', '-o', lib, os.path.join(ROOT, 'tests', 'late_streams.cpp'), '-ldl'], check=False)
    if q.returncode != 0:
        raise Skip('late_streams.cpp does not compile here: ' + (q.stderr or q.stdout)[-300:])
    slow_exe = os.path.join(ctx.dir('glt_exe'), 'late_gpu_sph')
    open(slow_exe, 'w').write('#!/bin/sh\nLD_PRELOAD="%s" exec "%s"\n' % (lib, os.path.abspath(ctx.exe)))
    os.chmod(slow_exe, 0o755)
    base = dict(POLY, nrelax=0, tf=0.3, dtout=0.15, n=4000, ngravtree=2, nleafgrav=24, ngpusph=7)
    fast = dict(ngravorder=4, treeacc=0.6, nvpred=3, cn3='0.3d0', hnewton='3d-4', ngpusphprec=2, ngravdevtree=1, ngravrebuild=-1)
    cases = [('double', {}, {}), ('double_fastdp', {'SPHGPU_FASTDP': '1', 'SPHGPU_FLAGMOD': '50'}, dict(n=8200)),
             ('single_pairs', {'SPHGPU_FLAGMOD': '50'}, dict(n=8200, ngpusphprec=1)),
             ('fast', {}, fast), ('fast_every4', {}, dict(fast, ngravevery=4)), ('fast_left', {'SPHGPU_FLAGMOD': '1000', 'SPHGPU_NOROOM': '9'}, dict(fast, ngravevery=4)),
             ('fast_again', {'STARSMASHER_TREE_NODES': '200'}, dict(fast, ngravevery=4, ngravbal=1))]
    names_env = ('SPHGPU_FASTDP', 'SPHGPU_FLAGMOD', 'SPHGPU_NOROOM', 'STARSMASHER_TREE_NODES', 'LATE_STREAMS', 'LATE_SEED', 'LATE_KERNEL')
    saved = {k: os.environ.get(k) for k in names_env}
    def go(tag, exe, env, kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('glt_' + tag)
        try:
            p, e = run(exe, d, np=1, timeout=300, **dict(base, **kw))
        except subprocess.TimeoutExpired:      # (a kernel can wait for ever for another that got the wrong work)
            raise Fail('%s: the run did not end in 300 s' % tag)
        f = sorted(f for f in os.listdir(d) if (f.startswith('out') or f in ('restartrad.sph', 'energy0.sph')) and f.endswith('.sph'))
        if p.returncode != 0 or len(f) < 3:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        m = re.search(r'^late_streams: (\d+) kernels;(.*)$', p.stderr, re.M)
        return [(x, open(os.path.join(d, x), 'rb').read()) for x in f], [int(c.split(':')[0]) for c in m.group(2).split() if not c.endswith(':0')] if m and int(m.group(1)) > 0 else []
    out = []
    try:
        for tag, env, kw in cases:
            a, _ = go(tag, ctx.exe, env, kw)
            b, streams = go(tag + '_all', slow_exe, dict(env, LATE_STREAMS='all'), kw)
            if not streams:
                raise Skip('the kernels of this executable cannot be made late (is the CUDA library linked in it, or a new version of it?)')
            for s in ['all'] + streams + (['sort'] if 'n' in kw else []):
                if s == 'sort':
                    b, _ = go(tag + '_sort', slow_exe, dict(env, LATE_KERNEL='RadixSortOnesweep'), kw)
                elif s != 'all':
                    b, _ = go('%s_%d' % (tag, s), slow_exe, dict(env, LATE_STREAMS=str(s), LATE_SEED=str(s)), kw)
                other = [x[0] for x, y in zip(a, b) if x != y] if len(a) == len(b) else ['the number of dumps']
                if other:
                    raise Fail('%s: with %s late other bytes in %s' % (tag, {'all': 'all the streams', 'sort': 'the sorts'}.get(s, 'the stream %s' % s), ', '.join(other)))
            out.append('%s: %d' % (tag, len(streams)))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the same bytes with each stream late, and with all of them (the streams of each case: %s)' % ', '.join(out)

def t_point_mass(ctx):
    """With the tree the gravity of a point particle (a black hole) is a direct sum over all the particles, on the CPUs and on the GPU.

    A black hole of 1000 times the mass of a small star is put at three radii from its centre, and a few steps are made (ngravtree=1 with every executable, 2 with the GPU one).  Its potential and
    its acceleration in the last dump must be the exact sums over the particles of that dump, made here (the tree alone is wrong by about 1e-5), with the same bytes for 1 and 4 threads.  Then a
    black hole as heavy as the star is put inside it, among the particles it is softened with: the two trees must agree with each other and with the direct sum for all (ngravtree=0).
    """
    out = []
    base = dict(POLY, nrelax=0, n=2000)
    for tag, exe in (('gpu', ctx.exe), ('cpu', ctx.cpu_exe)):
        if not exe:
            continue
        d0 = ctx.dir('pm_%s_star' % tag)
        run(exe, d0, np=1, **dict(base, tf=1, dtout=1))
        star = sorted(f for f in os.listdir(d0) if f.startswith('out') and f.endswith('.sph'))[-1]
        def go(name, gt, th, which, **kw):
            d = ctx.dir('pm_%s_%s_%d_t%d' % (tag, name, gt, th))
            shutil.copy(os.path.join(d0, star), os.path.join(d, 'star.sph'))
            p, e = run(exe, d, np=1, threads=th, **dict(base, init="'hyp'", startfile1="'star.sph'", e0='1d0', ngravtree=gt, treeacc=0.45, nleafgrav=24, **kw))
            f = sorted(f for f in os.listdir(d) if f.startswith('out') and f.endswith('.sph'))
            if p.returncode != 0 or not f:
                raise Fail('%s, %s, ngravtree=%d: the run stopped\n%s' % (tag, name, gt, (p.stdout + p.stderr)[-800:]))
            tm, part = read_dump(os.path.join(d, f[which]), full=True)
            if part[-1][12] != 0.0:
                raise Fail('the last particle is not the black hole')
            return part, open(os.path.join(d, f[which]), 'rb').read()
        trees = (1, 2) if tag == 'gpu' else (1,)
        for gt in trees:
            far = dict(mbh='2d2', rp='0.5d0', sep0='0.6d0', tf='5.d-3', dtout='5.d-3')
            part, f1 = go('far', gt, 1, -1, **far)
            if go('far', gt, 4, -1, **far)[1] != f1:
                raise Fail('%s, ngravtree=%d: 1 and 4 threads do not give the same bytes' % (tag, gt))
            h = part[-1]
            pot, acc = [], ([], [], [])
            for q in part[:-1]:
                dx = [q[k] - h[k] for k in range(3)]
                r = math.sqrt(sum(v * v for v in dx))
                if r <= 2 * max(h[4], q[4]):
                    raise Fail('a particle is inside the softening of the black hole')
                pot.append(-q[3] / r)
                for k in range(3):
                    acc[k].append(q[3] * dx[k] / r ** 3)
            a = [math.fsum(v) for v in acc]
            dphi = abs(h[14] / math.fsum(pot) - 1.0)
            da = math.sqrt(sum((x - y) ** 2 for x, y in zip(h[9:12], a)) / sum(x * x for x in a))
            if dphi > 1e-7 or da > 1e-7:
                raise Fail('%s, ngravtree=%d: the potential of the black hole differs by %.1e from the exact sum and its acceleration by %.1e (limit 1e-7)' % (tag, gt, dphi, da))
            out.append('%s, ngravtree=%d: potential to %.0e and acceleration to %.0e' % (tag, gt, dphi, da))
        near = {gt: go('near', gt, 1, 0, mbh='2d-1', rp='0.05d0', sep0='0.1d0', tf='1.d-3', dtout='1.d-3')[0][-1] for gt in (0,) + trees}
        for gt in trees:
            dphi = abs(near[gt][14] / near[0][14] - 1.0)
            da = math.sqrt(sum((x - y) ** 2 for x, y in zip(near[gt][9:12], near[0][9:12])) / sum(x * x for x in near[0][9:12]))
            if dphi > 1e-6 or da > 1e-5:
                raise Fail('%s, a black hole inside the star: ngravtree=%d and 0 differ by %.1e in its potential (limit 1e-6) and %.1e in its acceleration (limit 1e-5)' % (tag, gt, dphi, da))
            out.append('%s, inside the star %d against 0: %.0e and %.0e' % (tag, gt, dphi, da))
    return '; '.join(out)

def t_gravity_every(ctx):
    """ngravevery=k finds the gravity in one step of every k at most and predicts it in the others, with an error that gravevtol bounds.

    An unrelaxed polytrope (nrelax=0) is run with the tree on the GPU and ngpusph=7.  ngravevery=1 (the default, and written) must give the bytes of the code without the option.  With k=4
    the energy stays close to that of k=1, log0.sph counts the steps with a predicted gravity and gives the largest error measured, and the bytes are the same with 1 and 4 threads, with the step
    as the CPU makes it (SPHGPU_NOINT), with the check of the device against the CPU (SPHGPU_INTCHECK) and with the gravity started before the forces (SPHGPU_GRAVFIRST).  A smaller gravevtol finds
    the gravity more often.  When the pool of the visit of the tree is too small (STARSMASHER_TREE_POOL) the CPU takes some of the calculations, and the bytes are those of the step that the CPU makes.
    Two stars that pass each other end where they do with k=1, because each calculation gives back what the predicted steps before it have lost: the distance and the velocity agree to 5e-5 (1.5e-5 in
    the runs this limit comes from, 8e-4 without the return), and the total energy of every row stays within 1e-4 (4e-5; 3e-4 if the potential energy of a predicted step were the sum of the predictions
    of the particles).  Two stars that meet at a high speed, with a step that falls by hundreds of times where they touch, keep the energy to 6e-4 (1.3e-4 in the runs this limit comes from; 2.8e-3 when
    what was lost is given back as if the next step were as long as the last one).  A star at rest with little viscosity (alpha=0.1) keeps its energy to 5e-4 for 260 dynamical times (1.6e-4 with k=1): ngravevery=16 is made 4, which log0.sph says, because
    with lines followed for longer it loses or gains energy all the time (3.7e-3 in this run).  A run that starts from the checkpoint of step 1000 gives the last dump of the run that went on, a black hole that swallows gas (reat)
    keeps its energy and velocity, block steps turn the option off and say so, and values outside 1..16 and a negative gravevtol are refused.
    """
    out = []
    if not ctx.exe:
        raise Fail('no GPU executable')
    base = dict(POLY, nrelax=0, tf=1.5, dtout=0.5, n=2000, ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7)
    names_env = ('SPHGPU_NOINT', 'SPHGPU_INTCHECK', 'SPHGPU_GRAVFIRST', 'SPHGPU_NODIRECT', 'STARSMASHER_TREE_POOL')
    saved = {k: os.environ.get(k) for k in names_env}
    def dumps(d):
        return [(f, open(os.path.join(d, f), 'rb').read()) for f in sorted(os.listdir(d)) if f.startswith('out') and f.endswith('.sph')]
    def same(x, y):      # (without tjumpahead in the header, see t_gpu_rebuild)
        return len(x) == len(y) and x[:88] == y[:88] and x[96:] == y[96:]
    def go(tag, env={}, threads=None, **kw):
        for k in names_env:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('ge_%s' % tag)
        p, e = run(ctx.exe, d, np=1, threads=threads, **dict(base, **kw))
        if not dumps(d):
            raise Fail('%s: no dump was written\n%s' % (tag, (p.stdout + p.stderr)[-800:]))
        return d, energies(e), dumps(d)
    def counts(d):
        log = open(os.path.join(d, 'log0.sph'), errors='replace').read()
        m = re.search(r'gravity: found in (\d+) steps and predicted in (\d+) \(ngravevery=(\d+)\); largest relative error of a prediction:\s+(\S+)', log)
        if not m:
            raise Fail('log0.sph does not count the steps with a predicted gravity')
        return int(m.group(1)), int(m.group(2)), float(m.group(4))
    try:
        d1, e1, f1 = go('default')
        d, e, f = go('k1', ngravevery=1)
        if e != e1 or f != f1:
            raise Fail('ngravevery=1 changes the energies or a dump of the default')
        out.append('k=1: %d rows, %d dumps, the bytes of the default' % (len(e1), len(f1)))
        d4, e4, f4 = go('k4', ngravevery=4)
        if f4 == f1:
            raise Fail('ngravevery=4 gave the bytes of k=1: nothing was predicted')
        nc, npr, err = counts(d4)
        drift = max(abs(x[4] - e1[0][4]) for x in e4) / abs(e1[0][4])
        if npr == 0 or drift > 1e-3:
            raise Fail('k=4: %d steps predicted, the energy moves by %.2e of the total (limit 1e-3)' % (npr, drift))
        out.append('k=4: gravity found in %d steps and predicted in %d (largest error %.1e), energy kept to %.1e' % (nc, npr, err, drift))
        for tag, kw in (('t4', dict(threads=4)), ('noint', dict(env={'SPHGPU_NOINT': '1'})), ('check', dict(env={'SPHGPU_INTCHECK': '1'})), ('gravfirst', dict(env={'SPHGPU_GRAVFIRST': '1'}))):
            d, e, f = go('k4' + tag, ngravevery=4, **kw)
            if e != e4 or f != f4:
                raise Fail('k=4 with %s does not give the bytes of k=4 with the defaults' % tag)
        out.append('the same bytes with 4 threads, without the integration on the device, with its check and with the gravity before the forces')
        few = [go('k4pool' + tag, ngravevery=4, env=dict(STARSMASHER_TREE_POOL='20', **kw))[1:] for tag, kw in (('', {}), ('noint', {'SPHGPU_NOINT': '1'}), ('nodirect', {'SPHGPU_NODIRECT': '1'}))]
        if few[1] != few[0] or few[2] != few[0]:
            raise Fail('k=4 with a small pool for the visit of the tree: the step that the device makes does not give the bytes of the one that the CPU makes')
        out.append('and with a pool so small that the visits are made again')
        d, e, f = go('k4poolcheck', ngravevery=4, env=dict(STARSMASHER_TREE_POOL='20', SPHGPU_INTCHECK='1'))
        if e != few[0][0] or f != few[0][1]:
            raise Fail('k=4 with a small pool for the visit of the tree: the check of the device (SPHGPU_INTCHECK) changes a byte')
        # a star at rest
        d, e, f = go('rest', n=1000, nrelax=1, trelax='0.2d0', treloff='4.d0', tf=60, dtout='1.d30', alpha='0.1d0', beta='0.2d0', ngravevery=16)
        r = [x for x in e if x[0] > 8]
        gain = max(abs(x[4] / r[0][4] - 1) for x in r)
        if 'ngravevery*cn1 is at most 1.25 (a star gains energy with more): ngravevery=4' not in open(os.path.join(d, 'log0.sph'), errors='replace').read():
            raise Fail('ngravevery=16 with cn1=0.3 is not made 4, or log0.sph does not say so')
        if gain > 5e-4:
            raise Fail('a star at rest, k=4: its energy moves by %.1e of the total in %d steps (limit 5e-4)' % (gain, len(r)))
        out.append('a star at rest keeps its energy to %.1e for %d steps (k=16, made 4)' % (gain, len(r)))
        # two stars that pass each other without touching
        def orbit(k):
            d = ctx.dir('ge_orbit%d' % k)
            for i in '12':
                open(os.path.join(d, 'sph.start%su' % i), 'wb').write(star)
            p, e = run(ctx.exe, d, np=1, **dict(base, init="'hyp'", sep0=2, rp='0.8d0', vinf2='0d0', tf=4, dtout=4, treeacc=0.3, nleafgrav=8, ngravevery=k, gravevtol='0.d0'))
            if p.returncode != 0 or len(dumps(d)) < 2:
                raise Fail('two stars, k=%d: the run stopped\n%s' % (k, (p.stdout + p.stderr)[-800:]))
            t, q = read_dump(os.path.join(d, dumps(d)[-1][0]))
            h = len(q) // 2
            c = [[sum(a[3] * a[i] for a in w) / sum(a[3] for a in w) for i in (0, 1, 2, 5, 6, 7)] for w in (q[:h], q[h:])]
            w = [x[4] for x in energies(e)]
            return t, [b - a for a, b in zip(*c)], sum(a[3] for a in q), max(abs(x - w[0]) for x in w) / abs(w[0])
        star = dumps(go('star', n=2000, nrelax=1, tf=6, dtout=6)[0])[-1][1]
        (t1, a, m, r1), (t2, b, m, r4) = orbit(1), orbit(4)
        # (a run ends at the first step after tf: the second orbit is taken to the time of the first)
        s, r3 = t1 - t2, sum(x * x for x in b[:3]) ** 1.5
        b = [x + s * v - 0.5 * s * s * m * x / r3 for x, v in zip(b[:3], b[3:])] + [v - s * m * x / r3 for x, v in zip(b[:3], b[3:])]
        dr, dv = (math.sqrt(sum((x - y) ** 2 for x, y in zip(a[i:i + 3], b[i:i + 3])) / sum(x * x for x in a[i:i + 3])) for i in (0, 3))
        if dr > 5e-5 or dv > 5e-5:
            raise Fail('two stars that pass each other, k=4: their distance differs from that of k=1 by %.1e and their velocity by %.1e (limit 5e-5)' % (dr, dv))
        if r4 > 1e-4:
            raise Fail('two stars that pass each other, k=4: the energy moves by %.1e of the total (limit 1e-4; %.1e with k=1)' % (r4, r1))
        out.append('two stars that pass each other end at the distance of k=1 to %.1e and with its velocity to %.1e, energy kept to %.1e (%.1e with k=1)' % (dr, dv, r4, r1))
        # two stars that meet at a high speed: the step falls by hundreds of times where they touch
        def meet(k):
            d = ctx.dir('ge_meet%d' % k)
            for i in '12':
                open(os.path.join(d, 'sph.start%su' % i), 'wb').write(star)
            p, e = run(ctx.exe, d, np=1, **dict(base, init="'hyp'", sep0='0.56d0', rp='0.21d0', vinf2='320.d0', tf='0.2d0', dtout='1.d30', nvpred=3, cn1='0.4d0', cn3='0.6d0', cnsteep='0.6d0', ngravevery=k, gravevtol='1.d-3'))
            if p.returncode != 0:
                raise Fail('two stars that meet at a high speed, k=%d: the run stopped\n%s' % (k, (p.stdout + p.stderr)[-800:]))
            w = [x[4] for x in energies(e)]
            return max(abs(x - w[0]) for x in w) / abs(w[0])
        r1, r3 = meet(1), meet(3)
        if r3 > 6e-4:
            raise Fail('two stars that meet at a high speed, k=3: the energy moves by %.1e of the total (limit 6e-4; %.1e with k=1)' % (r3, r1))
        out.append('two stars that meet at a high speed keep the energy to %.1e (%.1e with k=1)' % (r3, r1))
        n = [counts(go('tol%d' % i, ngravevery=16, gravevtol=t)[0]) for i, t in enumerate(('1.d-2', '1.d-3', '1.d-5'))]
        if not n[0][0] <= n[1][0] < n[2][0]:
            raise Fail('a smaller gravevtol does not find the gravity more often: %s' % n)
        out.append('k=16: gravity found in %d, %d and %d steps with gravevtol 1e-2, 1e-3 and 1e-5' % tuple(x[0] for x in n))
        long = dict(tf=12, dtout='1.d30', ngravevery=3)
        d, e, f = go('long', **long)
        ck = os.path.join(d, 'restartrad.sph')
        if not os.path.exists(ck):
            raise Fail('the run of %d rows wrote no checkpoint (it needs more than 1000 steps)' % len(e))
        shutil.copy(ck, os.path.join(ctx.dir('ge_restart'), 'restartrad.sph'))
        d, e, g = go('restart', **long)
        if not same(f[-1][1], g[-1][1]):
            raise Fail('the last dump of the run that starts from the checkpoint of step 1000 differs from the one of the run that went on')
        out.append('k=3: the run started from the checkpoint of step 1000 gives the last dump of the run that went on')
        # a black hole that swallows gas (reat): the forces made again after it are not the predicted ones, which are of the particles as they were
        def eat(k):
            d = ctx.dir('ge_eat%d' % k)
            open(os.path.join(d, 'star.sph'), 'wb').write(f1[-1][1])
            p, e = run(ctx.exe, d, np=1, **dict(base, init="'hyp'", startfile1="'star.sph'", mbh='1d0', e0='1d0', rp='0.2d0', sep0='0.6d0', reat='0.1d0', tf=0.5, dtout=0.1, ngravevery=k))
            f = dumps(d)
            if p.returncode != 0 or not f:
                raise Fail('the run with a black hole stopped (k=%d)\n%s' % (k, (p.stdout + p.stderr)[-800:]))
            etot = [float(x[4]) + sum(float(v) for v in x[7:10]) for x in (l.split() for l in open(e)) if len(x) == 10]      # (with what was swallowed)
            tm, part = read_dump(os.path.join(d, f[-1][0]))
            return len(part), part[-1][5:8], max(abs(v - etot[0]) for v in etot) / abs(etot[0]), d
        n1, v1, r1, d = eat(1)
        n4, v4, r4, d = eat(4)
        npr = counts(d)[1]
        dv = math.sqrt(sum((a - b) ** 2 for a, b in zip(v1, v4)) / sum(a * a for a in v1))
        if npr == 0 or r4 > 1e-2 or dv > 1e-2:
            raise Fail('a black hole that swallows gas, k=4: %d steps predicted, the energy moves by %.2e (%.2e with k=1), its velocity differs by %.2e' % (npr, r4, r1, dv))
        out.append('with a black hole that swallows gas (%d particles left) the energy is kept to %.1e (%.1e with k=1) and its velocity agrees to %.1e' % (n4, r4, r1, dv))
        db, eb, fb = go('block1', nblock=1)
        dk, ek, fk = go('block4', nblock=1, ngravevery=4)
        if ek != eb or fk != fb or 'ngravevery>1 is not used' not in open(os.path.join(dk, 'log0.sph'), errors='replace').read():
            raise Fail('with block steps ngravevery=4 changes a bit, or log0.sph does not say that it is not used')
        out.append('block steps turn it off')
        for tag, kw, text in (('0', dict(ngravevery=0), 'ngravevery must be from 1 to 16'), ('17', dict(ngravevery=17), 'ngravevery must be from 1 to 16'),
                              ('neg', dict(ngravevery=4, gravevtol='-1.d0'), 'gravevtol must not be negative')):
            p, e = run(ctx.exe, ctx.dir('ge_bad%s' % tag), np=1, **dict(base, **kw))
            if (os.path.exists(e) and os.path.getsize(e) > 0) or text not in p.stdout + p.stderr:
                raise Fail('%s was not refused with its message\n%s' % (kw, (p.stdout + p.stderr)[-500:]))
        out.append('0, 17 and a negative gravevtol are refused')
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the gravity found every k steps: ' + '; '.join(out)

def t_velocity_prediction(ctx):
    """nvpred=2 and 3 predict the velocities at the half step from the last two or three accelerations: a smaller energy error for the same steps.

    Two unrelaxed polytropes collide with ngravtree=2 and ngpusph=7.  nvpred=1 (the default, and written) must give the bytes of the
    code without the option.  nvpred=2 and 3 must give an energy error at least three times smaller than nvpred=1, and the same bytes with
    1 and 4 threads, with the step as the CPU makes it (SPHGPU_NOINT) and with the check of the device against the CPU
    (SPHGPU_INTCHECK).  A run that starts from the checkpoint of step 1000 gives the last dump of the run that went on.  With alpha=2
    log0.sph asks for a smaller cn1.  Block steps turn it off and say so, and other values are refused.
    """
    out = []
    exe = ctx.exe
    saved = {k: os.environ.get(k) for k in ('SPHGPU_NOINT', 'SPHGPU_INTCHECK')}
    d0 = ctx.dir('vp_star')
    p, e = run(exe, d0, np=1, **dict(POLY, n=2000, tf=5, dtout=5))
    star = sorted(glob.glob(os.path.join(d0, 'out*.sph')))[-1]
    base = dict(POLY, nrelax=0, tf=6, dtout=3, sep0=1, rp='0.1d0', e0='1d0', init="'hyp'", ngravtree=2, treeacc=0.3, nleafgrav=24, ngpusph=7)
    base.pop('n')

    def go(tag, env={}, threads=None, **kw):
        for k in saved:
            os.environ.pop(k, None)
        os.environ.update(env)
        d = ctx.dir('vp_' + tag)
        for k in '12':
            shutil.copy(star, os.path.join(d, 'sph.start%su' % k))
        p, e = run(exe, d, np=1, threads=threads, **dict(base, **kw))
        f = [open(x, 'rb').read() for x in sorted(glob.glob(os.path.join(d, 'out*.sph')))]
        if not f:
            raise Fail('%s: no dump was written\n%s' % (tag, (p.stdout + p.stderr)[-800:]))
        en = energies(e)
        return en, f, max(abs(x[4] - en[0][4]) for x in en) / abs(en[0][4]), open(os.path.join(d, 'log0.sph'), errors='replace').read()
    try:
        e0, f0, r0, log = go('default')
        e1, f1, r1, log = go('one', nvpred=1)
        if e1 != e0 or f1 != f0:
            raise Fail('nvpred=1 changes the energies or a dump of the default')
        for np in (2, 3):
            e2, f2, r2, log = go('p%d' % np, nvpred=np)
            if f2 == f1 or 'nvpred=%d: the velocities are predicted' % np not in log:
                raise Fail('nvpred=%d gave the bytes of nvpred=1, or log0.sph does not name it' % np)
            if not r2 * 3 < r1:
                raise Fail('the energy moves by %.2e of the total with nvpred=%d and by %.2e with nvpred=1: less than three times smaller' % (r2, np, r1))
            out.append('the energy moves by %.1e in %d steps with nvpred=%d, by %.1e in %d with nvpred=1' % (r2, len(e2), np, r1, len(e1)))
            for tag, kw in (('t4', dict(threads=4)), ('noint', dict(env={'SPHGPU_NOINT': '1'})), ('check', dict(env={'SPHGPU_INTCHECK': '1'}))):
                e, f, r, log = go('p%d%s' % (np, tag), nvpred=np, **kw)
                if e != e2 or f != f2:
                    raise Fail('nvpred=%d with %s does not give the bytes of nvpred=%d with the defaults' % (np, tag, np))
        out.append('the same bytes with 4 threads, without the integration on the device and with its check')
        long = dict(POLY, n=2000, nrelax=0, tf=12, dtout='1.d30', ngravtree=2, treeacc=0.45, nleafgrav=24, ngpusph=7, nvpred=3)
        d = [ctx.dir('vp_long'), ctx.dir('vp_restart')]
        for k in saved:
            os.environ.pop(k, None)
        run(exe, d[0], np=1, **long)
        ck = os.path.join(d[0], 'restartrad.sph')
        if not os.path.exists(ck):
            raise Fail('the long run wrote no checkpoint (it needs more than 1000 steps)')
        shutil.copy(ck, d[1])
        run(exe, d[1], np=1, **long)
        last = [open(sorted(glob.glob(os.path.join(x, 'out*.sph')))[-1], 'rb').read() for x in d]
        if len(last[0]) != len(last[1]) or last[0][:88] != last[1][:88] or last[0][96:] != last[1][96:]:      # (without tjumpahead in the header)
            raise Fail('the last dump of the run that starts from the checkpoint of step 1000 differs from the one of the run that went on')
        out.append('a run started from the checkpoint of step 1000 gives the last dump of the run that went on')
        said = ['take cn1=0.3/alpha=' in go('alpha%d' % i, nvpred=3, tf=0.1, dtout=0.1, **kw)[3] for i, kw in enumerate((dict(alpha='2.d0', beta='4.d0'), dict(alpha='2.d0', beta='4.d0', cn1='0.15d0'), {}))]
        if said != [True, False, False]:
            raise Fail('log0.sph does not ask for a smaller cn1 with alpha=2, or asks for it where it is not needed: %s' % said)
        out.append('with alpha=2 log0.sph asks for a smaller cn1')
        short = dict(tf=0.5, dtout=0.5, nblock=1)
        b1, b2 = go('block1', **short), go('block3', nvpred=3, **short)
        if b1[:2] != b2[:2] or 'nvpred>1 is not used with block steps' not in b2[3]:
            raise Fail('with block steps nvpred=3 changes a bit, or log0.sph does not say that it is not used')
        out.append('block steps turn it off')
        for v in (0, 4):
            p, e = run(exe, ctx.dir('vp_bad%d' % v), np=1, **dict(POLY, nvpred=v))
            if (os.path.exists(e) and os.path.getsize(e) > 0) or 'nvpred must be 1, 2 or 3' not in p.stdout + p.stderr:
                raise Fail('nvpred=%d was not refused with its message\n%s' % (v, (p.stdout + p.stderr)[-500:]))
        out.append('0 and 4 are refused')
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return 'the velocities predicted from several accelerations: ' + '; '.join(out)

def t_gravity_order(ctx):
    """ngravorder=4 (the far field of the gravity tree with one order more) is more accurate than 3, and the GPU gives what the CPUs give.

    The accelerations and the potentials of a polytrope after a step are compared with those of the direct sum (ngravtree=0).  All the runs start from the same snapshot, so the
    difference is the error of the tree.  The particles of the snapshot are moved at random by a twentieth of their smoothing length: on the lattice of a new star many are at the same
    distance from the plane that divides a node, and with positions that differ in the last digit the CPUs and the GPU would make two different trees.  One in 200 is put at 2 to 4
    radii of the star: these have very large smoothing lengths, and with ngravorder=4 the leaves that hold them are divided in groups, each with a visit of its own.  ngravorder=3, written, must give the bytes of the default.  At the same opening angle the errors of order
    4 are 4 to 10 times smaller, and they fall with the angle faster than those of order 3; with a GPU the tree on the CPUs and on the GPU differ by much less than the error of the tree.
    Any other value is refused.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    base = dict(POLY, nrelax=0, tf='0.012d0', dtout='0.006d0', n=8000, nleafgrav=16)
    start = []
    def go(tag, **kw):
        d = ctx.dir('go_%s' % tag)
        if start:
            open(os.path.join(d, 'restartrad.sph'), 'wb').write(start[0])
        p, e = run(ctx.exe, d, np=ctx.np, **dict(base, **kw))
        f = os.path.join(d, 'out0000.sph')
        if not os.path.exists(f):
            raise Fail('%s: no dump was written\n%s' % (tag, (p.stdout + p.stderr)[-800:]))
        return f
    first = bytearray(open(go('start', ngravtree=0), 'rb').read())
    pos = struct.unpack_from('<i', first, 0)[0] + 8
    rng = random.Random(7)
    for i in range(struct.unpack_from('<i', first, 4)[0]):
        q = struct.unpack_from('<5d', first, pos + 4)
        far = rng.uniform(0.4, 0.8) / math.sqrt(sum(q[c] ** 2 for c in range(3))) if i % 200 == 0 else 1
        struct.pack_into('<3d', first, pos + 4, *(far * q[c] + 0.05 * q[4] * rng.uniform(-1, 1) for c in range(3)))
        pos += struct.calcsize(PART_FMT) + 8
    start.append(bytes(first))
    def errs(f, r):      # root mean square of the difference of the accelerations and largest relative difference of the potentials
        a, b = read_dump(f, full=True)[1], read_dump(r, full=True)[1]
        if max(abs(x[c] - y[c]) for x, y in zip(a, b) for c in (0, 1, 2)) > 1e-5:
            raise Fail('%s and %s are not of the same state' % (f, r))
        return (math.sqrt(sum((x[c] - y[c]) ** 2 for x, y in zip(a, b) for c in (9, 10, 11)) / len(a)), max(abs(x[14] / y[14] - 1) for x, y in zip(a, b)))
    ref = go('direct', ngravtree=0)
    out = []
    trees = [1] if cpu else [1, 2]
    dump = {}
    for nt in trees:
        dump[nt, 4, '0.60'] = go('t%do4_60' % nt, ngravtree=nt, ngravorder=4, treeacc='0.60')
        dump[nt, 'default'] = go('t%d' % nt, ngravtree=nt)
        for o in (3, 4):
            for th in ('0.45', '0.25'):
                dump[nt, o, th] = go('t%do%d_%s' % (nt, o, th[2:]), ngravtree=nt, ngravorder=o, treeacc=th)
        if open(dump[nt, 'default'], 'rb').read() != open(dump[nt, 3, '0.45'], 'rb').read():
            raise Fail('ngravorder=3 changes a bit of the default (ngravtree=%d)' % nt)
        r = {k[1:]: errs(f, ref) for k, f in dump.items() if k[0] == nt and len(k) == 3}
        for th, lim in (('0.45', 0.5), ('0.25', 0.25)):
            if r[4, th][0] > lim * r[3, th][0] or r[4, th][1] > lim * r[3, th][1]:
                raise Fail('ngravtree=%d, treeacc=%s: the errors of order 4 (%.2e, %.2e) are not below %g of those of order 3 (%.2e, %.2e)' % ((nt, th) + r[4, th] + (lim,) + r[3, th]))
        if r[4, '0.60'][0] > 1.5 * r[3, '0.45'][0]:
            raise Fail('ngravtree=%d: the error of order 4 at 0.60 (%.2e) is more than 1.5 times that of order 3 at 0.45 (%.2e)' % (nt, r[4, '0.60'][0], r[3, '0.45'][0]))
        out.append('ngravtree=%d: rms error of the acceleration %.1e with order 3 and %.1e with 4 at 0.45, %.1e and %.1e at 0.25, %.1e with 4 at 0.60' % (nt, r[3, '0.45'][0], r[4, '0.45'][0], r[3, '0.25'][0], r[4, '0.25'][0], r[4, '0.60'][0]))
        dump[nt, 'err'] = r[4, '0.45'][0]
    if not cpu:
        for th in ('0.45', '0.60'):
            a, p = errs(dump[2, 4, th], dump[1, 4, th])
            if a > 0.01 * dump[1, 'err']:
                raise Fail('ngravorder=4, treeacc=%s: the accelerations of ngravtree=2 differ from those of 1 by %.2e rms, the error of the tree is %.2e' % (th, a, dump[1, 'err']))
            out.append('the GPU and the CPUs differ by %.1e rms at %s' % (a, th))
    for bad in (2, 5):
        p, e = run(ctx.exe, ctx.dir('go_bad%d' % bad), np=1, **dict(base, ngravtree=1, ngravorder=bad))
        if (os.path.exists(e) and os.path.getsize(e) > 0) or 'ngravorder must be 3 or 4' not in p.stdout + p.stderr:
            raise Fail('ngravorder=%d was not refused with its message\n%s' % (bad, (p.stdout + p.stderr)[-500:]))
    out.append('2 and 5 are refused')
    return '; '.join(out)

def hot_particle(src, dst, r0, light, hot, ball=0.0, speed=0.0):
    """Copies the dump src to dst with one particle, the one whose distance from the centre is nearest to r0, made light times lighter and hot times hotter; and so those within the
    distance ball of it.  With speed they are thrown along x."""
    data = bytearray(open(src, 'rb').read())
    n, first, size = struct.unpack_from('<i', data, 4)[0], struct.unpack_from('<i', data, 0)[0] + 8, struct.calcsize(PART_FMT) + 8
    at = min((first + i * size + 4 for i in range(n)), key=lambda q: abs(math.sqrt(math.fsum(v * v for v in struct.unpack_from('<3d', data, q))) - r0))
    x = struct.unpack_from('<3d', data, at)
    for q in [at] if ball <= 0.0 else [q for q in range(first + 4, first + n * size + 4, size) if math.dist(struct.unpack_from('<3d', data, q), x) < ball]:
        struct.pack_into('<d', data, q + 24, struct.unpack_from('<d', data, q + 24)[0] / light)
        struct.pack_into('<d', data, q + 96, struct.unpack_from('<d', data, q + 96)[0] * hot)
        if speed:
            struct.pack_into('<d', data, q + 48, struct.unpack_from('<d', data, q + 48)[0] + speed)
    open(dst, 'wb').write(data)

def stirred(src, dst, seed=3):
    """Copies the dump src to dst with every particle thrown towards the centre at three times its distance from it a unit of time, and at random by up to 1 in each direction; its mass falls by up to 100 times and its internal energy
    goes from a tenth to 10 times, at random."""
    data, rng = bytearray(open(src, 'rb').read()), random.Random(seed)
    n, first, size = struct.unpack_from('<i', data, 4)[0], struct.unpack_from('<i', data, 0)[0] + 8, struct.calcsize(PART_FMT) + 8
    for q in range(first + 4, first + n * size + 4, size):
        x = struct.unpack_from('<4d', data, q)
        struct.pack_into('<d', data, q + 24, x[3] * 100.0 ** -rng.random())
        struct.pack_into('<3d', data, q + 48, *(-3.0 * v + rng.uniform(-1.0, 1.0) for v in x[:3]))
        struct.pack_into('<d', data, q + 96, struct.unpack_from('<d', data, q + 96)[0] * 10.0 ** rng.uniform(-1.0, 1.0))
    open(dst, 'wb').write(data)

def late_library(ctx, name):
    """late_streams.cpp, which makes streams of the GPU late (see there), compiled as a library to be loaded before the program; None without a compiler for it."""
    cxx, lib = shutil.which(os.environ.get('CXX', 'g++')), os.path.join(ctx.dir(name), 'late_streams.so')
    if not cxx or sh([cxx, '-std=c++11', '-shared', '-fPIC', '-O1', '-o', lib, os.path.join(ROOT, 'tests', 'late_streams.cpp'), '-ldl'], check=False).returncode:
        return None
    return lib

def star_runs(ctx, name, star, says):
    """The runs of the tests in which some particles of a star are changed by hand.  go(tag, start=(dump, r0, light, hot, ...)) starts from the dump with that particle (see hot_particle), copy= from a dump as it is, two= makes the
    file star.sph of a 'hyp' run.  It gives the process, the energies, the dumps, the largest relative change of the energy, the text of log0.sph and how often the words says are in it."""
    def go(tag, start=None, env={}, copy=None, two=None, first=None, change=None, **kw):
        d = ctx.dir('%s_%s' % (name, tag))
        for s in start if isinstance(start, list) else [start] if start else []:      # (a list: one particle after the other, all but the first one in the file that is already there)
            hot_particle(s[0] or os.path.join(d, 'restartrad.sph'), os.path.join(d, 'restartrad.sph'), *s[1:])
        if first:      # (the length of the first step, which a run that starts from a file takes from its header)
            with open(os.path.join(d, 'restartrad.sph'), 'r+b') as f:
                f.seek(112)
                f.write(struct.pack('<d', first))
        if change:
            change(os.path.join(d, 'restartrad.sph'))
        if copy:
            shutil.copy(copy, os.path.join(d, 'restartrad.sph'))
        if two:
            hot_particle(*two[:1] + (os.path.join(d, 'star.sph'),) + two[1:])
        old = {a: os.environ.get(a) for a in env}
        os.environ.update(env)
        try:
            p, e = run(ctx.exe, d, **dict(star, **dict({'threads': 4, 'np': 1}, **kw)))
        finally:
            for a, v in old.items():
                os.environ.pop(a) if v is None else os.environ.__setitem__(a, v)
        E = [float(l.split()[4]) for l in open(e)] if os.path.exists(e) else []
        f = sorted(glob.glob(os.path.join(d, 'out*.sph')))
        g = os.path.join(d, 'log0.sph')
        log = open(g, errors='replace').read() if os.path.exists(g) else ''
        return p, E, f, max(abs(x / E[0] - 1) for x in E) if E else 9.0, log, log.count(says)
    return go

def t_steep_step(ctx):
    """cnsteep keeps the energy of a run with a light particle much hotter than its neighbours, which without it gains energy at every step.

    A polytrope settles for six time units; then one of its particles is made 200 times lighter and 3000 times hotter, and the run goes on from there.  The particle
    pushes its neighbours to the edge of its kernel and swings in the hole.  With nvpred=3 and cn3=0.3, and cnsteep=0.6, the energy must hold within 2.d-2 with the three kernels, with
    cn1=0.3 and 0.4, and with nvpred=1 and cn3=0.1; without cnsteep it must be lost with each kernel (more than 0.1: if it is not, this test sees nothing).  cnsteep=0, and cnsteep=0.6 in
    the star with no hot particle, must give the bytes of a run without the option; the bytes must be the same with 1 and 3 threads.  On a GPU the forces of the device in double and in
    single precision must hold the energy too, in the same number of steps within 3%.  Values that cannot be used are refused.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    star = dict(POLY, n=1300, nrelax=0, starmass='1.d0', starradius='1.d0', nnopt=23, nvpred=3, ngpusph=0, ngravtree=1, treeacc=0.45, nleafgrav=24)
    def go(tag, start=None, **kw):
        d = ctx.dir('steep_%s' % tag)
        if start:
            hot_particle(*start[:1] + (os.path.join(d, 'restartrad.sph'),) + start[1:])
        p, e = run(ctx.exe, d, np=1, **dict(star, **dict({'threads': 4}, **kw)))
        E = [float(l.split()[4]) for l in open(e)] if os.path.exists(e) else []
        f = sorted(glob.glob(os.path.join(d, 'out*.sph')))
        return p, E, f, max(abs(x / E[0] - 1) for x in E) if E else 9.0
    def quiet(q):
        return open(q[2][-1], 'rb').read() if q[2] else None
    first, plain = {}, {}
    for k in (0, 1, 2):
        q = plain[k] = go('star%d' % k, tf='6.d0', dtout='6.d0', nkernel=k, cn3='0.3d0')
        if q[0].returncode or not q[2]:
            raise Fail('the star of kernel %d: return code %d\n%s' % (k, q[0].returncode, (q[0].stdout + q[0].stderr)[-800:]))
        first[k] = q[2][-1]
        if quiet(go('same%d' % k, tf='6.d0', dtout='6.d0', nkernel=k, cn3='0.3d0', cnsteep='0.6d0')) != quiet(q):
            raise Fail('cnsteep=0.6 changes a star with no hot particle (nkernel=%d)' % k)
    case = {k: (first[k], 0.1, 200.0, 3000.0) for k in first}
    on = dict(dtout='1.d30', cnsteep='0.6d0')
    # where each kernel has lost its energy without cnsteep: not later, because the step goes to zero as the energy grows
    end = {0: '6.56d0', 1: '6.22d0', 2: '6.17d0'}
    for k in (0, 1, 2):
        q = go('off%d' % k, case[k], tf=end[k], dtout='1.d30', nkernel=k, cn3='0.3d0')
        if q[0].returncode == 0 and q[3] < 0.1:
            raise Fail('without cnsteep the energy moves only by %.1e (nkernel=%d): the particle does not make its hole, and this test sees nothing' % (q[3], k))
    worst, steps = 0.0, {}
    for tag, k, kw in [('k%d' % k, k, dict(cn3='0.3d0')) for k in (0, 1, 2)] + [('long%d' % k, k, dict(cn1='0.4d0', cn3='0.3d0')) for k in (0, 2)] + [('one', 2, dict(nvpred=1, cn3='0.1d0'))]:
        q = go(tag, case[k], nkernel=k, tf=end[k], **dict(on, **kw))
        if q[0].returncode or q[3] > 2e-2:
            raise Fail('%s, nkernel=%d: return code %d, the energy moves by %.1e of itself\n%s' % (kw, k, q[0].returncode, q[3], (q[0].stdout + q[0].stderr)[-400:]))
        worst, steps[tag] = max(worst, q[3]), (len(q[1]), q)
    out = ['the energy holds within %.1e with the three kernels, and is lost without it' % worst]
    if quiet(go('threads', case[2], nkernel=2, cn3='0.3d0', **dict(on, threads=3, tf='6.2d0', dtout='0.2d0'))) != quiet(go('thread', case[2], nkernel=2, cn3='0.3d0', **dict(on, threads=1, tf='6.2d0', dtout='0.2d0'))):
        raise Fail('the result depends on the number of threads')
    if quiet(go('zero', tf='6.d0', dtout='6.d0', nkernel=2, cn3='0.3d0', cnsteep='0.d0')) != quiet(plain[2]):
        raise Fail('cnsteep=0 changes a bit of a run without the option')
    out.append('a star with no hot particle keeps its bytes')
    if not cpu:
        for tag, kw in (('double', dict(ngpusphprec=0)), ('mixed', dict(ngpusphprec=1)), ('single', dict(ngpusphprec=2))):
            for k in (0, 2):
                q = go('%s%d' % (tag, k), case[k], nkernel=k, tf=end[k], cn3='0.3d0', ngpusph=7, ngravtree=2, **dict(on, **kw))
                if q[0].returncode or q[3] > 2e-2 or abs(len(q[1]) / steps['k%d' % k][0] - 1) > 0.03:
                    raise Fail('on the device (%s, nkernel=%d): return code %d, the energy moves by %.1e of itself, %d steps against %d of the CPUs' % (kw, k, q[0].returncode, q[3], len(q[1]), steps['k%d' % k][0]))
        out.append('so does the device, in double and in single precision')
    for tag, kw, say in (('small', dict(cnsteep='0.05d0'), 'cnsteep must be 0 (off) or at least 0.1'), ('cn4', dict(cnsteep='0.6d0', cn4='1.d0'), 'cnsteep does not work with cn4')):
        q = go(tag, tf='1.d0', nkernel=2, **kw)
        if q[1] or say not in q[0].stdout + q[0].stderr:
            raise Fail('%s was not refused with its message\n%s' % (kw, (q[0].stdout + q[0].stderr)[-500:]))
    out.append('values that cannot be used are refused')
    return 'cnsteep: ' + '; '.join(out)
def t_fast_settings(ctx):
    """nfast=1 is the settings for shorter runs written one by one, and what sph.input says besides it wins.

    A star that is not relaxed is run with nfast=1 and with every option of the group written by hand: the energies and the dumps must have the same bytes, and other ones than with the
    defaults.  The same with nfast=1 and some of the options written with values of their own, with alpha=2, where cn1 is 0.6/alpha, with nintvar=1, where nheatbal cannot be used and the steps are shorter, and with block steps, where the options that need shared steps stay at their defaults.  An
    executable without the GPU takes the tree of the CPUs and leaves the SPH to them.  log0.sph lists the values, and nfast=2 is refused.
    """
    exe = ctx.exe or ctx.cpu_exe
    cpu = exe.endswith('_cpu_sph')
    base = dict(POLY, nrelax=0, n=4000, tf='0.3d0', dtout='0.1d0')
    group = dict(dict(ngravtree=1) if cpu else dict(ngravtree=2, ngpusph=7, ngpusphprec=2, ngravdevtree=1), nleafgrav=24, ngravorder=4, treeacc='0.60d0', ngravrebuild=-1, hnewton='3.d-4', cnsteep='0.6d0')
    shared = dict(nvpred=3, nheatbal=1, cn1='0.4d0', cn3='0.6d0', ntie=256, ngravevery=3, gravevtol='1.d-3', ngravbal=1)
    own = dict(dict() if cpu else dict(ngpusphprec=0), treeacc='0.45d0', ngravevery=1, cn3='0.1d0')
    def go(tag, **kw):
        d = ctx.dir('fs_%s' % tag)
        p, e = run(exe, d, np=1, **dict(base, **kw))
        dumps = sorted(f for f in os.listdir(d) if re.match(r'out\d+\.sph$', f))
        if p.returncode or len(dumps) != 4:
            raise Fail('%s: return code %d, %d dumps\n%s' % (tag, p.returncode, len(dumps), (p.stdout + p.stderr)[-800:]))
        return [open(os.path.join(d, f), 'rb').read() for f in ['energy0.sph'] + dumps], open(os.path.join(d, 'log0.sph'), errors='replace').read()
    extra = os.environ.pop('STARSMASHER_TEST_EXTRA', None)      # (it would write some of these options in every run)
    try:
        plain = go('defaults')[0]
        for tag, short, long in (('all', {}, dict(group, **shared)), ('own', own, dict(dict(group, **shared), **own)), ('block', dict(nblock=1), dict(group, nblock=1)),
                                 ('visc', dict(alpha='2.d0', beta='4.d0'), dict(group, **dict(shared, cn1='0.3d0', alpha='2.d0', beta='4.d0'))),
                                 ('entropy', dict(nintvar=1), dict(group, **dict(shared, nheatbal=0, ntie=0, cn1='0.3d0', cn3='0.3d0', ngravevery=4, nintvar=1)))):
            a, log = go(tag, nfast=1, **short)
            b = go(tag + '_by_hand', **long)[0]
            if a != b:
                raise Fail('%s: nfast=1 does not give the bytes of the same options written by hand (%d of %d files differ)' % (tag, sum(x != y for x, y in zip(a, b)), len(a)))
            if a == plain:
                raise Fail('%s: nfast=1 gives the bytes of the defaults' % tag)
            if not re.search(r'^nfast=1: nvpred=.* ngravevery=%d ' % dict(all=3, own=1, block=1, visc=3, entropy=4)[tag], log, flags=re.M):
                raise Fail('%s: log0.sph does not list the values' % tag)
        p, e = run(exe, ctx.dir('fs_bad'), np=1, **dict(base, nfast=2))
        if (os.path.exists(e) and os.path.getsize(e) > 0) or 'nfast must be 0 or 1' not in p.stdout + p.stderr:
            raise Fail('nfast=2 was not refused with its message\n%s' % (p.stdout + p.stderr)[-500:])
    finally:
        if extra is not None:
            os.environ['STARSMASHER_TEST_EXTRA'] = extra
    return 'the bytes of the options written by hand: all of them, with some of them written besides nfast=1, with alpha=2 (cn1=0.3), with nintvar=1 (nheatbal=0, cn1=cn3=0.3), and with block steps; 2 is refused'

def t_heat_balance(ctx):
    """nheatbal=1: the internal energy pays for the work of the pressure and the viscosity exactly, whatever the length of the step.

    Without gravity the kinetic and the internal energy of the half steps, which are those in the files, must then have the same sum in the whole run, to the rounding: a polytrope that flies apart, with the three
    kernels, and a star whose particles are thrown together, where the viscosity does as much work as the pressure, within 1.d-12 of it (without nheatbal it moves by more than 1.d-7: if it does not, this test
    sees nothing).  So with two ranks, with nav=4, and on a GPU in double precision; within 1.d-6 in single.
    With gravity, the star with a light hot particle of steep_step, which swings among its neighbours: with cnsteep=0.6 the energy must hold within 5.d-3 with the three kernels, and 3 times better than without
    nheatbal; with cn1=0.4 and cn3=0.6 too.  In a hot bubble that would lose more than all its internal energy in the first step, every particle must keep a positive one, in every file.  The bytes must not depend on the threads nor on a stop: a run that starts from the checkpoint of another one ends as that one.  nheatbal=0 must give the bytes of a run without
    the option.  On a GPU a step that the device ends must have the bytes of one that the CPU ends, on every path.  With block steps and with nintvar=1 the run must be that with nheatbal=0, with a line in log0.sph that says so; values that cannot be used are refused.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    star = dict(POLY, n=1300, nrelax=0, starmass='1.d0', starradius='1.d0', nnopt=23, nvpred=3, ngpusph=0, ngravtree=1, treeacc=0.45, nleafgrav=24, cn3='0.3d0')
    def go(tag, start=None, env={}, copy=None, **kw):
        d = ctx.dir('heat_%s' % tag)
        if start:
            (hot_particle if len(start) > 1 else stirred)(*start[:1] + (os.path.join(d, 'restartrad.sph'),) + start[1:])
        if copy:
            shutil.copy(copy, os.path.join(d, 'restartrad.sph'))
        old = {a: os.environ.get(a) for a in env}
        os.environ.update(env)
        try:
            p, e = run(ctx.exe, d, **dict(star, **dict({'threads': 4, 'np': 1}, **kw)))
        finally:
            for a, v in old.items():
                os.environ.pop(a) if v is None else os.environ.__setitem__(a, v)
        E = [float(l.split()[4]) for l in open(e)] if os.path.exists(e) else []
        f = sorted(glob.glob(os.path.join(d, 'out*.sph')))
        g = os.path.join(d, 'log0.sph')
        return p, E, f, max(abs(x / E[0] - 1) for x in E) if E else 9.0, open(g, errors='replace').read() if os.path.exists(g) else ''
    def last(q):
        return open(q[2][-1], 'rb').read() if q[2] else None
    def ok(tag, q):
        if q[0].returncode or not q[2]:
            raise Fail('%s: return code %d\n%s' % (tag, q[0].returncode, (q[0].stdout + q[0].stderr)[-800:]))
        return q
    # without gravity: how much K+U of the files moves, of itself
    def moves(tag, **kw):
        q, w = ok(tag, go('free_' + tag, **dict(dict(ngr=0, tf='1.2d0', dtout='0.2d0'), **kw))), []
        for f in q[2][1:]:
            p = read_dump(f, full=True)[1]
            w.append(math.fsum(a[3] * (0.5 * (a[6] ** 2 + a[7] ** 2 + a[8] ** 2) + a[12]) for a in p))
        if len(w) < 4:
            raise Fail('%s: only %d files' % (tag, len(w)))
        return max(abs(x / w[0] - 1) for x in w)
    without, most = {}, 0.0
    for k in (0, 1, 2):
        without[k] = moves('without%d' % k, nkernel=k)
        if without[k] < 1e-7:
            raise Fail('without nheatbal and without gravity K+U moves only by %.1e (nkernel=%d): this test sees nothing' % (without[k], k))
        most = max(most, moves('with%d' % k, nkernel=k, nheatbal=1), moves('long%d' % k, nkernel=k, nheatbal=1, cn1='0.5d0', cn3='0.6d0', nvpred=1 + k))
    thrown = dict(start=(ok('the star', go('settled', tf='6.d0', dtout='6.d0', nkernel=2))[2][-1],), tf='6.3d0', dtout='0.03d0', cn1='0.1d0', cn3='0.1d0')
    without[3] = moves('thrown', nkernel=2, **thrown)
    if without[3] < 1e-7:
        raise Fail('without nheatbal and without gravity K+U moves only by %.1e in a star thrown together: this test sees nothing' % without[3])
    most = max(most, moves('thrown_with', nkernel=2, nheatbal=1, **thrown))
    ways = [('two ranks', dict(np=2, threads=2), 1e-12), ('thrown two ranks', dict(thrown, np=2, threads=2), 1e-12), ('thrown nav4', dict(thrown, nav=4, navsw=1), 1e-12)]
    if not cpu:
        ways += [(a + b, dict(c, **kw), tol) for a, c in (('', {}), ('thrown ', thrown)) for b, kw, tol in (('double', dict(ngpusph=7, ngpusphprec=0), 1e-12),
                 ('two devices', dict(ngpusph=7, ngpusphprec=0, env={'SPHGPU_NDEV': '2'}), 1e-12), ('mixed', dict(ngpusph=7, ngpusphprec=1), 1e-6), ('single', dict(ngpusph=7, ngpusphprec=2), 1e-6))]
    if most > 1e-12:
        raise Fail('without gravity K+U moves by %.1e with nheatbal=1 (%.1e without)' % (most, max(without.values())))
    for tag, kw, tol in ways:
        m = moves(tag.replace(' ', '_'), nkernel=2, nheatbal=1, **kw)
        if m > tol:
            raise Fail('%s: without gravity K+U moves by %.1e with nheatbal=1' % (tag, m))
    out = ['without gravity K+U moves by %.0e at most, and by %.0e to %.0e without it' % (most, min(without.values()), max(without.values()))]
    case = {}
    for k in (0, 1, 2):
        case[k] = (ok('the star of kernel %d' % k, go('star%d' % k, tf='6.d0', dtout='6.d0', nkernel=k))[2][-1], 0.1, 200.0, 3000.0)
    on = dict(nheatbal=1, cnsteep='0.6d0', dtout='1.d30')
    worst, less = 0.0, 1e30
    for k in (0, 1, 2):
        a = go('guard%d' % k, case[k], tf='6.5d0', nkernel=k, **dict(on, nheatbal=0))
        for tag, kw in (('k', {}), ('far', dict(cn1='0.4d0', cn3='0.6d0'))):
            q = go('%s%d' % (tag, k), case[k], tf='6.5d0', nkernel=k, **dict(on, **kw))
            if q[0].returncode or q[3] > 5e-3 or (tag == 'k' and q[3] > a[3] / 3) or 'nheatbal=1: the internal energy pays' not in q[4]:
                raise Fail('%s, nkernel=%d: return code %d, the energy moves by %.1e of itself (%.1e without nheatbal)\n%s' % (kw, k, q[0].returncode, q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
            worst = max(worst, q[3])
            less = min(less, a[3] / q[3]) if tag == 'k' else less
    out.append('with a light hot particle the energy holds within %.1e, %.0f times better than without it' % (worst, less))
    # a bubble of hot light particles that flies apart: in the first step du/dt takes from some of them many times what they have (a file at every step)
    bubble = case[2][:1] + (0.4, 100.0, 300.0, 0.25)
    apart = dict(on, cnsteep='0.d0', cn1='0.4d0', cn3='0.6d0', nkernel=2, tf='6.15d0', dtout='-1.d0')
    def least(tag, **kw):
        q = go(tag, bubble, **dict(apart, **kw))
        u = [min(a[12] for a in read_dump(f, full=True)[1]) for f in q[2]]
        if q[0].returncode or len(u) < 5 or not min(u) > 0.0:
            raise Fail('%s: return code %d after %d files, the least internal energy is %s\n%s' % (tag, q[0].returncode, len(u), min(u) if u else None, (q[0].stdout + q[0].stderr)[-400:]))
        return len(u), min(u)
    n, u = least('bubble')
    out.append('in a bubble that flies apart the internal energy stays positive (%.2g at least, %d steps)' % (u, n - 1))
    if last(go('threads', case[2], nkernel=2, **dict(on, threads=3, tf='6.2d0', dtout='0.2d0'))) != last(go('thread', case[2], nkernel=2, **dict(on, threads=1, tf='6.2d0', dtout='0.2d0'))):
        raise Fail('the result depends on the number of threads')
    if last(ok('zero', go('zero', case[2], nkernel=2, nheatbal=0, tf='6.1d0', dtout='0.1d0'))) != last(ok('without', go('without', case[2], nkernel=2, tf='6.1d0', dtout='0.1d0'))):
        raise Fail('nheatbal=0 changes a bit of a run without the option')
    def restart(tag, env={}, **kw):
        q = ok(tag, go(tag, case[2], env=env, **kw))
        ck = os.path.join(os.path.dirname(q[2][-1]), 'restartrad.sph')
        if read_dump(ck)[0] <= read_dump(case[2][0])[0]:
            raise Fail('%s: the run of %d steps wrote no checkpoint' % (tag, len(q[1])))
        if last(go(tag + 'again', copy=ck, env=env, **kw)) != last(q):
            raise Fail('%s: a run that starts from a checkpoint of another one does not end as that one' % tag)
        return q
    long = dict(on, nkernel=2, tf='7.d0', dtout='7.d0')
    q = restart('long', **long)
    out.append('the bytes do not depend on the threads, nor on a stop in a run of %d steps' % len(q[1]))
    if not cpu:
        noint, flag = {'SPHGPU_NOINT': '1'}, {'SPHGPU_FLAGMOD': '7'}
        for k, prec in ((0, 2), (2, 2), (0, 1), (0, 0), (2, 0)):
            dev = dict(on, nkernel=k, ngpusph=7, ngravtree=2, ngpusphprec=prec, ngravdevtree=1 if prec else 0, tf='6.15d0', dtout='0.05d0')
            r = ok('noint', go('noint%d%d' % (k, prec), case[k], env=noint, **dev))
            for tag, env in (('dev', {}), ('nokeep', {'SPHGPU_NOKEEP': '1'}), ('nostate', {'SPHGPU_NOSTATE': '1'}), ('noendone', {'SPHGPU_NOENDONE': '1'}), ('nodtdev', {'SPHGPU_NODTDEV': '1'}),
                             ('dtwrong', {'SPHGPU_DTWRONG': '7'}), ('noahead', {'SPHGPU_NOAHEAD': '1'}), ('nodirect', {'SPHGPU_NODIRECT': '1'}), ('check', {'SPHGPU_INTCHECK': '1'}), ('flag', flag)):
                q = ok(tag, go('%s%d%d' % (tag, k, prec), case[k], env=env, **dev))
                if tag == 'flag':      # (the CPU solves every seventh particle, whose last bits are its own)
                    r = ok('flagnoint', go('flagnoint%d%d' % (k, prec), case[k], env=dict(flag, **noint), **dev))
                if last(q) != last(r) or len(q[1]) != len(r[1]):
                    raise Fail('the device (%s, nkernel=%d, ngpusphprec=%d) does not give the bytes of the CPU: %d and %d steps' % (tag, k, prec, len(q[1]), len(r[1])))
        for prec in (0, 2):
            dev = dict(ngpusph=7, ngravtree=2, ngpusphprec=prec, ngravdevtree=1 if prec else 0)
            least('devbubble%d' % prec, **dev)
            dev = dict(apart, dtout='0.05d0', **dev)
            if last(ok('devapart', go('devapart%d' % prec, bubble, **dev))) != last(ok('cpuapart', go('cpuapart%d' % prec, bubble, env=noint, **dev))):
                raise Fail('the device does not give the bytes of the CPU in the bubble that flies apart (ngpusphprec=%d)' % prec)
        restart('devlong', **dict(long, ngpusph=7, ngravtree=2, ngpusphprec=2, ngravdevtree=1))
        out.append('the device gives the bytes of the CPU on every path of the step')
    for tag, kw in (('blocks', dict(nblock=1, nkernel=2, nvpred=1)), ('entropy', dict(nintvar=1, nkernel=2))):
        q = go(tag, tf='0.1d0', dtout='0.1d0', nheatbal=1, **kw)
        if q[0].returncode or 'nheatbal=0' not in q[4]:
            raise Fail('%s does not turn nheatbal off with a line in log0.sph\n%s' % (tag, (q[0].stdout + q[0].stderr)[-500:]))
        if last(q) != last(go(tag + '0', tf='0.1d0', dtout='0.1d0', nheatbal=0, **kw)):
            raise Fail('%s turns nheatbal off, but the run is not that with nheatbal=0' % tag)
    q = go('two', tf='1.d0', nkernel=2, nheatbal=2)
    if q[1] or 'nheatbal must be 0 or 1' not in q[0].stdout + q[0].stderr:
        raise Fail('nheatbal=2 was not refused with its message\n%s' % (q[0].stdout + q[0].stderr)[-500:])
    out.append('block steps and nintvar=1 turn it off')
    return 'nheatbal: ' + '; '.join(out)

def t_tied_particles(ctx):
    """ntie>0: the light particles that ask for the shortest steps go with the flow of their neighbours, and the momentum and the energy stay what they were.

    A polytrope settles for six time units; then one of its particles, or all those of a small ball, are made much lighter and hotter, and the run goes on with nvpred=3, nheatbal=1, cnsteep=0.6, cn1=0.4 and
    cn3=0.6.  With ntie=256 it must need less than two thirds of the steps of ntie=0, with the three kernels, and the energy must hold within 1.d-2.  Two such stars that fall on each other must
    keep it within 5.d-3, in no more steps than with ntie=0 (a tied particle that keeps its place in the flow, and does not go where the pressure leaves it at rest, lets energy in there and needs
    twice the steps).  A light particle without heat must not hold the run for ever (one that pays in every step for the difference between its own acceleration and that of its neighbours stays as
    cold as it is, and its limit as short), and one with much more heat than its neighbours, which would blow them away, must not be tied.
    One that flies through its neighbours is stopped, and they get the energy of its motion: the printed energy must not move by more than twice what it does with ntie=0 (if the next prediction
    holds that energy once more it moves three times as much).  In a star whose particles are thrown about at random such a particle must end as hot as the one that is free, within 15% (it ends 30%
    hotter if it gets that energy itself, and in a violent collision that goes on without end).  Without gravity the momentum of the files must stay the same to
    1.d-13 of the sum of the absolute values, and the kinetic and the internal energy together to 1.d-12 (in single precision to 1.d-7 and 1.d-6).  The bytes must not depend on the threads nor on a stop (a run that starts from the checkpoint of another
    one ends as that one, and so one that starts from an ordinary file with nvpred=1).  Two and three processes do the same.  In the star with no such particle, and with ntie=0, they must be those of a run without the option.  On a GPU a step that the
    device ends must have the bytes of one that the CPU ends, on every path and in each precision.  Where it cannot be used (block steps, nheatbal=0, a relaxation) the run must be that with ntie=0, with
    a line in log0.sph that says so; values out of the range are refused.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    star = dict(POLY, n=1300, nrelax=0, starmass='1.d0', starradius='1.d0', nnopt=23, nvpred=3, ngpusph=0, ngravtree=1, treeacc=0.45, nleafgrav=24, cn3='0.3d0')
    go = star_runs(ctx, 'tied', star, 'particles go with their neighbours')
    def last(q):
        return open(q[2][-1], 'rb').read() if q[2] else None
    def ok(tag, q):
        if q[0].returncode or not q[2]:
            raise Fail('%s: return code %d\n%s' % (tag, q[0].returncode, (q[0].stdout + q[0].stderr)[-800:]))
        return q
    on = dict(nheatbal=1, cnsteep='0.6d0', cn1='0.4d0', cn3='0.6d0', dtout='1.d30')
    first = {k: ok('the star of kernel %d' % k, go('star%d' % k, tf='6.d0', dtout='6.d0', nkernel=k))[2][-1] for k in (0, 1, 2)}
    one = {k: (first[k], 0.4, 100.0, 300.0) for k in first}
    ball = {k: (first[k], 0.4, 100.0, 300.0, 0.15) for k in first}
    worst, less = 0.0, 1e30
    for name, case in (('one', one), ('ball', ball)):
        for k in (0, 1, 2):
            a, q = (go('%s%d_%d' % (name, k, m), case[k], tf='7.d0', nkernel=k, ntie=m, **on) for m in (0, 256))
            if a[0].returncode or q[0].returncode or not q[5] or q[3] > 1e-2 or 3 * len(q[1]) > 2 * len(a[1]):
                raise Fail('%s, nkernel=%d: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself (%.1e with ntie=0)\n%s' %
                           (name, k, q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
            worst, less = max(worst, q[3]), min(less, len(a[1]) / len(q[1]))
    out = ['%.1f times fewer steps at least, the energy holds within %.1e' % (less, worst)]
    a, q = (go('cold_%d' % m, (first[2], 0.4, 100.0, 1e-12), first=1e-6, tf='6.3d0', nkernel=2, ntie=m, **on) for m in (0, 256))
    if a[0].returncode or q[0].returncode or not q[5] or q[3] > 1e-3 or len(q[1]) > 2 * len(a[1]) + 20:
        raise Fail('a light particle without heat: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself (%.1e with ntie=0)\n%s' %
                   (q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
    a, q = (go('bomb_%d' % m, (first[2], 0.4, 30.0, 1e4), first=1e-6, tf='7.d0', nkernel=2, ntie=m, **on) for m in (0, 256))
    if a[0].returncode or q[0].returncode or q[3] > 2 * a[3]:
        raise Fail('a light particle with more heat than its neighbours: return codes %d and %d, %d steps against %d; the energy moves by %.1e of itself (%.1e with ntie=0)\n%s' %
                   (q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
    for k in (0, 2):
        a, q = (go('fly%d_%d' % (k, m), (first[k], 0.4, 30.0, 30.0, 0.0, 10.0), first=1e-6, tf='6.2d0', nkernel=k, ntie=m, **on) for m in (0, 256))
        if a[0].returncode or q[0].returncode or not q[5] or q[3] > 2 * a[3]:
            raise Fail('a light particle that flies through its neighbours, nkernel=%d: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself (%.1e with ntie=0)\n%s' %
                       (k, q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
    def stir(path):
        # (the light particle is the one with the least mass; the others get 0.6 times their velocity of the sound, in a direction at random)
        data, rng = bytearray(open(path, 'rb').read()), random.Random(5)
        size = struct.calcsize(PART_FMT) + 8
        at = range(struct.unpack_from('<i', data, 0)[0] + 12, len(data), size)[:struct.unpack_from('<i', data, 4)[0]]
        least = min(at, key=lambda q: struct.unpack_from('<d', data, q + 24)[0])
        for q in at:
            if q != least:
                c = 0.6 * math.sqrt(10.0 / 27.0 * struct.unpack_from('<d', data, q + 96)[0])
                struct.pack_into('<3d', data, q + 48, *(v + c * rng.gauss(0.0, 1.0) for v in struct.unpack_from('<3d', data, q + 48)))
        open(path, 'wb').write(data)
    def light(path):
        return min(read_dump(path, full=True)[1], key=lambda p: p[3])[12]
    for k in (1, 2):
        a, q = (ok('stirred', go('stir%d_%d' % (k, m), (first[k], 0.4, 30.0, 100.0), first=1e-6, change=stir, tf='8.d0', nkernel=k, ntie=m, **dict(on, dtout='2.d0'))) for m in (0, 256))
        hot = light(q[2][-1]) / light(a[2][-1])
        if not q[5] or abs(hot - 1) > 0.15:
            raise Fail('a light hot particle in a stirred star, nkernel=%d: it ends with %.2f times the internal energy of the one that is free (%d steps against %d, %d of them with tied particles)' %
                       (k, hot, len(q[1]), len(a[1]), q[5]))
    fall = dict(on, init="'hyp'", startfile1="'star.sph'", startfile2="'star.sph'", sep0='2.8d0', rp='1.2d0', vinf2='0.d0', tf='7.d0', nkernel=2)
    a, q = (go('fall_%d' % m, two=(first[2], 0.7, 100.0, 300.0, 0.3), ntie=m, **fall) for m in (0, 256))
    if a[0].returncode or q[0].returncode or not q[5] or q[3] > 5e-3 or 10 * len(q[1]) > 11 * len(a[1]):
        raise Fail('two stars that fall on each other: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself (%.1e with ntie=0)\n%s' %
                   (q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], a[3], (q[0].stdout + q[0].stderr)[-400:]))
    out.append('and within %.1e in the encounter of two stars (%.1e without it)' % (q[3], a[3]))
    # without gravity: the momentum and K+U of the files
    def moves(tag, case, **kw):
        q, w, m = ok(tag, go('free_' + tag, case, **dict(dict(on, ngr=0, tf='6.6d0', dtout='0.1d0', ntie=256), **kw))), [], []
        if not q[5]:
            raise Fail('%s: nobody is tied' % tag)
        for f in q[2]:
            p = read_dump(f, full=True)[1]
            w.append(math.fsum(a[3] * (0.5 * (a[6] ** 2 + a[7] ** 2 + a[8] ** 2) + a[12]) for a in p))
            m.append([math.fsum(a[3] * a[c] for a in p) for c in (6, 7, 8)] + [math.fsum(a[3] * abs(a[c]) for a in p for c in (6, 7, 8))])
        if len(w) < 4:
            raise Fail('%s: only %d files' % (tag, len(w)))
        return max(abs(x / w[0] - 1) for x in w), max(abs(a[c] - m[0][c]) / max(b[3] for b in m) for a in m for c in (0, 1, 2))
    ways = [('%s%d' % (a, k), c[k], dict(nkernel=k), 1e-12) for k in (0, 1, 2) for a, c in (('one', one), ('ball', ball))]
    if not cpu:
        ways += [('%s_%d' % (a, p), c[2], dict(nkernel=2, ngpusph=7, ngpusphprec=p), 1e-6 if p else 1e-12) for p in (0, 1, 2) for a, c in (('one', one), ('ball', ball))]
    most = [0.0, 0.0]
    for tag, case, kw, tol in ways:
        e, m = moves(tag, case, **kw)
        if e > tol or m > (1e-13 if tol < 1e-10 else 1e-7):      # (in single precision the two forces of a pair are not opposite to the last bit)
            raise Fail('%s: without gravity K+U moves by %.1e of itself, the momentum by %.1e' % (tag, e, m))
        if tol < 1e-10:
            most = [max(most[0], e), max(most[1], m)]
    out.append('without gravity K+U moves by %.0e and the momentum by %.0e at most' % tuple(most))
    for m in (2, 3):      # (the bytes depend on the number of processes, as without the option)
        a, q = (go('ranks%d_%d' % (m, v), ball[2], tf='7.d0', nkernel=2, ntie=v, np=m, threads=2, **on) for v in (0, 256))
        if a[0].returncode or q[0].returncode or not q[5] or q[3] > 1e-2 or 3 * len(q[1]) > 2 * len(a[1]):
            raise Fail('%d processes: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself\n%s' %
                       (m, q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], (q[0].stdout + q[0].stderr)[-400:]))
        e, w = moves('ranks%d' % m, ball[2], nkernel=2, np=m, threads=2)
        if e > 1e-12 or w > 1e-13:
            raise Fail('%d processes: without gravity K+U moves by %.1e of itself, the momentum by %.1e' % (m, e, w))
    out.append('two and three processes do the same')
    if last(go('threads', ball[2], nkernel=2, ntie=256, **dict(on, threads=3, tf='6.2d0', dtout='0.2d0'))) != last(go('thread', ball[2], nkernel=2, ntie=256, **dict(on, threads=1, tf='6.2d0', dtout='0.2d0'))):
        raise Fail('the result depends on the number of threads')
    # a star with no such particle: not even the last bit changes (what tie.f90 finds for the shortest limit may differ from dt in the last bit)
    calm = [dict(nkernel=k, hnewton=h, ngravorder=o) for k, h, o in ((2, '0.d0', 3), (0, '3.d-4', 4), (1, '3.d-4', 4), (2, '3.d-4', 4))]
    if not cpu:
        calm += [dict(nkernel=k, hnewton='3.d-4', ngravorder=4, ngravtree=2, ngpusph=7, ngpusphprec=r, ngravdevtree=r // 2) for r in (0, 2) for k in (0, 1, 2)]
    for i, c in enumerate(calm):
        a, q = (ok('quiet', go('quiet%d_%d' % (i, v), copy=first[c['nkernel']], ntie=v, **dict(on, tf='8.d0', dtout='2.d0', **c))) for v in (0, 256))
        if q[5] or last(q) != last(a):
            raise Fail('ntie=256 changes a star with no light hot particle (%s; %d steps, %d of them with tied particles)' % (' '.join('%s=%s' % kv for kv in c.items()), len(q[1]), q[5]))
    quiet = dict(on, nkernel=2, tf='6.2d0', dtout='0.2d0')
    if last(ok('zero', go('zero', one[2], ntie=0, **quiet))) != last(ok('none', go('none', one[2], **quiet))):
        raise Fail('ntie=0 changes a bit of a run without the option')
    def restart(tag, env={}, **kw):
        q = ok(tag, go(tag, ball[2], env=env, **kw))
        ck = os.path.join(os.path.dirname(q[2][-1]), 'restartrad.sph')
        if read_dump(ck)[0] <= read_dump(first[2])[0]:
            raise Fail('%s: the run of %d steps wrote no checkpoint' % (tag, len(q[1])))
        r = ok(tag + 'again', go(tag + 'again', copy=ck, env=env, **kw))
        if last(r) != last(q) or not r[5]:
            raise Fail('%s: a run that starts from a checkpoint of another one does not end as that one (%d of its steps with tied particles)' % (tag, r[5]))
        return q
    long = dict(on, nkernel=2, tf='9.d0', dtout='9.d0', cn1='0.015d0', cn3='0.015d0', ntie=256)
    q = restart('long', **long)
    single = dict(on, nkernel=2, nvpred=1, tf='6.2d0', dtout='0.1d0', ntie=256)
    a = ok('single', go('single', ball[2], **single))
    if last(go('singleagain', copy=a[2][-2], **single)) != last(a) or not a[5]:
        raise Fail('nvpred=1: a run that starts from a file of another one does not end as that one')
    out.append('the bytes do not depend on the threads, nor on a stop in a run of %d steps, %d of them with tied particles' % (len(q[1]), q[5]))
    if not cpu:
        noint, flag = {'SPHGPU_NOINT': '1'}, {'SPHGPU_FLAGMOD': '7'}
        both = {2: [one[2], (None, 0.45, 50.0, 1e-10)]}      # (the limit of the cold one is many times shorter than that of the hot one, which stays tied all the same)
        for k, prec, case in ((0, 2, one), (2, 2, ball), (0, 1, ball), (0, 0, ball), (2, 0, one), (1, 2, ball), (2, 2, both), (2, 0, both)):
            dev = dict(on, nkernel=k, ngpusph=7, ngravtree=2, ngpusphprec=prec, ngravdevtree=1 if prec else 0, tf='6.3d0', dtout='0.1d0', ntie=256)
            r = ok('noint', go('noint%d%d' % (k, prec), case[k], env=noint, **dev))
            if not r[5]:
                raise Fail('nobody is tied (nkernel=%d, ngpusphprec=%d)' % (k, prec))
            for tag, env in (('dev', {}), ('nokeep', {'SPHGPU_NOKEEP': '1'}), ('nostate', {'SPHGPU_NOSTATE': '1'}), ('noendone', {'SPHGPU_NOENDONE': '1'}), ('nodtdev', {'SPHGPU_NODTDEV': '1'}),
                             ('dtwrong', {'SPHGPU_DTWRONG': '7'}), ('noahead', {'SPHGPU_NOAHEAD': '1'}), ('nodirect', {'SPHGPU_NODIRECT': '1'}), ('check', {'SPHGPU_INTCHECK': '1'}), ('flag', flag)):
                q = ok(tag, go('%s%d%d' % (tag, k, prec), case[k], env=env, **dev))
                if tag == 'flag':      # (the CPU solves every seventh particle, whose last bits are its own)
                    r = ok('flagnoint', go('flagnoint%d%d' % (k, prec), case[k], env=dict(flag, **noint), **dev))
                if last(q) != last(r) or len(q[1]) != len(r[1]) or q[5] != r[5]:
                    raise Fail('the device (%s, nkernel=%d, ngpusphprec=%d) does not give the bytes of the CPU: %d and %d steps, %d and %d of them with tied particles' %
                               (tag, k, prec, len(q[1]), len(r[1]), q[5], r[5]))
        for prec in (0, 2):
            dev = dict(fall, ngpusph=7, ngravtree=2, ngpusphprec=prec, ngravdevtree=1 if prec else 0, dtout='3.5d0', ntie=256)
            q, r = (ok('fall on the device', go('devfall%d_%d' % (prec, m), two=(first[2], 0.7, 100.0, 300.0, 0.3), env=e, **dev)) for m, e in enumerate(({}, noint)))
            if last(q) != last(r) or q[5] != r[5] or not q[5] or q[3] > 5e-3:
                raise Fail('the encounter of two stars on the device (ngpusphprec=%d): %d and %d steps, %d and %d of them with tied particles, the energy moves by %.1e of itself' %
                           (prec, len(q[1]), len(r[1]), q[5], r[5], q[3]))
        restart('devlong', **dict(long, ngpusph=7, ngravtree=2, ngpusphprec=2, ngravdevtree=1))
        out.append('the device gives the bytes of the CPU on every path of the step')
        for m, env in ((2, {}), (1, {'SPHGPU_NDEV': '2'})):      # (two processes, or two devices: the CPU ends the steps)
            dev = dict(on, nkernel=2, ngpusph=7, ngravtree=2, np=m, threads=2)
            a, q = (go('two%d_%d' % (m, v), ball[2], env=env, tf='7.d0', ntie=v, **dev) for v in (0, 256))
            if a[0].returncode or q[0].returncode or not q[5] or q[3] > 1e-2 or 3 * len(q[1]) > 2 * len(a[1]):
                raise Fail('%d processes with the SPH on the GPU: return codes %d and %d, %d steps against %d, %d of them with tied particles; the energy moves by %.1e of itself\n%s' %
                           (m, q[0].returncode, a[0].returncode, len(q[1]), len(a[1]), q[5], q[3], (q[0].stdout + q[0].stderr)[-400:]))
        e, w = moves('twodev', ball[2], nkernel=2, np=2, threads=2, ngpusph=7)
        if e > 1e-12 or w > 1e-13:
            raise Fail('two processes with the SPH on the GPU: without gravity K+U moves by %.1e of itself, the momentum by %.1e' % (e, w))
        out.append('two processes and two devices do the same')
    for tag, kw in (('blocks', dict(nblock=1, nvpred=1)), ('nobalance', dict(nheatbal=0)), ('relaxation', dict(nrelax=1, trelax=1.0))):
        kw = dict(dict(on, tf='6.05d0', dtout='0.05d0', nkernel=2), **kw)
        q = go(tag, one[2], ntie=256, **kw)
        if q[0].returncode or 'nstartramp and nav=4: ntie=0' not in q[4]:
            raise Fail('%s does not turn ntie off with a line in log0.sph\n%s' % (tag, (q[0].stdout + q[0].stderr)[-500:]))
        if last(q) != last(go(tag + '0', one[2], ntie=0, **kw)):
            raise Fail('%s turns ntie off, but the run is not that with ntie=0' % tag)
    for tag, kw, say in (('many', dict(ntie=2000), 'ntie must be from 0 to 1024'), ('heavy', dict(ntie=10, tielight='0.9d0'), 'tielight must be above 0 and at most 0.5')):
        q = go(tag, tf='1.d0', nkernel=2, **kw)
        if q[1] or say not in q[0].stdout + q[0].stderr:
            raise Fail('%s was not refused with its message\n%s' % (kw, (q[0].stdout + q[0].stderr)[-500:]))
    out.append('where it cannot be used it is off')
    return 'ntie: ' + '; '.join(out)

def t_few_steps(ctx):
    """nfew: the few particles with the shortest limits make short steps of their own, all the others a longer one, and what they give to each other stays exact.

    A polytrope settles for six time units; then one of its particles, or all those of a small ball, are made much lighter and hotter, and the run goes on with the settings for shorter runs.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    star = dict(POLY, n=1300, nrelax=0, starmass='1.d0', starradius='1.d0', nnopt=23, nvpred=3, ngpusph=0, ngravtree=1, treeacc=0.45, nleafgrav=24, cn3='0.3d0')
    go = star_runs(ctx, 'few', star, 'particles make shorter steps')
    def must(right, say, *q):
        if not right:
            raise Fail(say + ''.join('\n%s' % (a[0].stdout + a[0].stderr)[-400:] for a in q))
    def last(q):
        return open(q[2][-1], 'rb').read() if q[2] else None
    def ok(tag, q):
        must(q[0].returncode == 0 and q[2], '%s: return code %d' % (tag, q[0].returncode), q)
        return q
    on = dict(nheatbal=1, cnsteep='0.6d0', cn1='0.4d0', cn3='0.6d0', dtout='1.d30')
    dev = dict(ngpusph=7, ngravtree=2, ngpusphprec=2, ngravdevtree=1)
    first = {k: ok('the star of kernel %d' % k, go('star%d' % k, tf='6.d0', dtout='6.d0', nkernel=k))[2][-1] for k in (0, 1, 2)}
    one = {k: (first[k], 0.4, 100.0, 300.0) for k in first}
    ball = {k: (first[k], 0.4, 100.0, 300.0, 0.15) for k in first}
    out = []
    for where, how in (('', {}),) + (() if cpu else (('dev', dev),)):
        worst, less = 0.0, 1e30
        for name, case in (('one', one), ('ball', ball)):
            for k in (0, 1, 2):
                a, q = (go('%s%s%d_%d' % (where, name, k, m), case[k], first=1e-6, tf='7.d0', nkernel=k, nfew=m, **dict(on, **how)) for m in (0, 64))
                must(not a[0].returncode and not q[0].returncode and q[5] and q[3] < 1e-2 and 3 * len(q[1]) < 2 * len(a[1]), '%s%s, nkernel=%d: %d steps against %d, %d of them with short ones; the energy moves by %.1e of itself (%.1e with nfew=0)' %
                     (where, name, k, len(q[1]), len(a[1]), q[5], q[3], a[3]), q)
                worst, less = max(worst, q[3]), min(less, len(a[1]) / len(q[1]))
        out.append('%s%.1f times fewer steps at least, the energy holds within %.1e' % ('on the device ' if where else '', less, worst))
        for name, kw, two in (('fall', dict(sep0='2.8d0', rp='1.2d0', vinf2='0.d0', tf='7.d0'), (first[2], 0.7, 100.0, 300.0, 0.3)), ('shot', dict(sep0='2.8d0', rp='0.1d0', vinf2='10.d0', tf='3.d0'), (first[2], 0.7, 1.0, 1.0))):
            kw = dict(on, init="'hyp'", startfile1="'star.sph'", startfile2="'star.sph'", nkernel=2, ngravevery=3, gravevtol='1.d-3', **dict(kw, **how))
            a, q = (go('%s%s_%d' % (where, name, m), two=two, nfew=m, **kw) for m in (0, 64))
            must(not a[0].returncode and not q[0].returncode and q[5] and q[3] < max(5e-3, 4 * a[3]) and 10 * len(q[1]) < 9 * len(a[1]), '%s%s: %d steps against %d, %d of them with short ones; the energy moves by %.1e of itself (%.1e with nfew=0)' %
                 (where, name, len(q[1]), len(a[1]), q[5], q[3], a[3]), q)
            out.append('%d steps against %d and %.1e in %s' % (len(q[1]), len(a[1]), q[3], name))
        for name, case, kw in (('cold', (first[2], 0.4, 100.0, 1e-12), {}), ('bomb', (first[2], 0.4, 30.0, 1e4), {}), ('fly', (first[2], 0.4, 30.0, 30.0, 0.0, 10.0), {})):
            a, q = (go('%s%s_%d' % (where, name, m), case, first=1e-6, tf='6.3d0', nkernel=2, nfew=m, **dict(on, **how)) for m in (0, 64))
            must(not a[0].returncode and not q[0].returncode and q[5] and q[3] < max(1e-3, 2 * a[3]) and len(q[1]) <= len(a[1]) + 20, '%s%s: %d steps against %d, %d of them with short ones; the energy moves by %.1e of itself (%.1e with nfew=0)' %
                 (where, name, len(q[1]), len(a[1]), q[5], q[3], a[3]), q)
    # without gravity: the momentum and K+U of the files
    def moves(tag, case, **kw):
        q, w, m = ok(tag, go('free_' + tag, case, first=1e-6, **dict(dict(on, ngr=0, tf='6.6d0', dtout='0.1d0', nfew=64), **kw))), [], []
        must(q[5], '%s: nobody makes short steps' % tag)
        for f in q[2]:
            p = read_dump(f, full=True)[1]
            w.append(math.fsum(a[3] * (0.5 * (a[6] ** 2 + a[7] ** 2 + a[8] ** 2) + a[12]) for a in p))
            m.append([math.fsum(a[3] * a[c] for a in p) for c in (6, 7, 8)] + [math.fsum(a[3] * abs(a[c]) for a in p for c in (6, 7, 8))])
        must(len(w) >= 4, '%s: only %d files' % (tag, len(w)))
        return max(abs(x / w[0] - 1) for x in w), max(abs(a[c] - m[0][c]) / max(b[3] for b in m) for a in m for c in (0, 1, 2))
    most = [0.0, 0.0]
    for k in (0, 1, 2):
        for a, c in (('one', one), ('ball', ball)):
            e, m = moves('%s%d' % (a, k), c[k], nkernel=k)
            must(e < 1e-12 and m < 1e-13, '%s, nkernel=%d: without gravity K+U moves by %.1e of itself, the momentum by %.1e' % (a, k, e, m))
            most = [max(most[0], e), max(most[1], m)]
    out.append('without gravity K+U moves by %.0e and the momentum by %.0e at most' % tuple(most))
    # the files are written at their times
    for where, how in (('', {}),) + (() if cpu else (('dev', dev),)):
        worst, t0 = [], read_dump(first[2])[0]
        for each, tf in ((0.3, 7.35), (0.05, 6.63), (0.01, 6.307)):      # (long steps of 0.01 to 0.07)
            q = ok('files', go('%sfiles%g' % (where, each), ball[2], first=1.e-3, tf='%gd0' % tf, nkernel=2, nfew=64, **dict(on, dtout='%gd0' % each, **how)))
            late = [(struct.unpack_from('<d', open(f, 'rb').read(120), 60)[0], each * int(re.search(r'(\d+)\.sph', f).group(1))) for f in q[2]]
            late = [a - b for a, b in late if b > t0]      # (without those that were due before the start)
            # (the last one is that of the end of the run.  On the GPU a long step goes over the time of a file, which comes at its end, if the files are at least four such steps apart)
            must(q[5] and len(late) > int(tf / each) - int(t0 / each) and max(late[:-1]) < (each / 4 + 0.005 if where else 0.01), '%s: a file every %g: %d files, long steps of up to %s, files at %s after their times' %
                 (where, each, len(late), max(re.findall(r'nfew: dt= *(\S+) +is', q[4]), key=float), ' '.join('%.4f' % v for v in late)))
            worst.append(max(late[:-1]))
        out.append('files at most %s after their times' % ', '.join('%.4f' % v for v in worst))
    kw = dict(on, tf='6.2d0', dtout='0.2d0', nkernel=2, nfew=64)
    must(last(go('threads', ball[2], threads=3, **kw)) == last(go('thread', ball[2], threads=1, **kw)), 'the result depends on the number of threads')
    q = go('tie', ball[2], ntie=256, **kw)
    must('nfew: ntie=0' in q[4] and last(q) == last(go('thread', ball[2], threads=1, **kw)), 'nfew does not turn ntie off')
    kw = dict(on, nkernel=2, tf='6.2d0', dtout='0.2d0')
    must(last(ok('zero', go('zero', one[2], nfew=0, **kw))) == last(ok('none', go('none', one[2], **kw))), 'nfew=0 changes a bit of a run without the option')
    q = go('auto', one[2], nfew=-1, **dict(kw, **({} if cpu else dev)))
    must('nfew=-1: nfew=0' in q[4] and last(q) == last(go('auto0', one[2], nfew=0, **dict(kw, **({} if cpu else dev)))), 'nfew=-1 is not nfew=0 with %d particles' % 1300)
    def restart(tag, env={}, **kw):
        q = ok(tag, go(tag, ball[2], env=env, **kw))
        ck = os.path.join(os.path.dirname(q[2][-1]), 'restartrad.sph')
        must(read_dump(ck)[0] > read_dump(first[2])[0], '%s: the run of %d steps wrote no checkpoint' % (tag, len(q[1])))
        r = ok(tag + 'again', go(tag + 'again', copy=ck, env=env, **kw))
        must(last(r) == last(q) and r[5], '%s: a run that starts from a checkpoint of another one does not end as that one (%d of its steps with short ones)' % (tag, r[5]))
        return q
    long = dict(on, nkernel=2, tf='9.d0', dtout='9.d0', cn1='0.017d0', cn3='0.017d0', nfew=64)
    q = restart('long', **long)
    kw = dict(kw, nfew=64, dtout='0.1d0')
    a = ok('stop', go('stop', ball[2], **dict(kw, tf='6.4d0')))
    b = ok('goon', go('goon', copy=a[2][-2], **dict(kw, tf='7.d0')))
    must(b[5] and b[3] < 1e-2, 'a run that starts from an ordinary file: %d steps with short ones, the energy moves by %.1e of itself' % (b[5], b[3]))
    out.append('the bytes do not depend on the threads, nor on a stop in a run of %d steps, %d of them with short ones' % (len(q[1]), q[5]))
    if not cpu:
        def begun(path):      # (as after a checkpoint: two usual steps first.  A code that writes files that were due before the start writes them there)
            with open(path, 'r+b') as f:
                f.seek(56)
                f.write(struct.pack('<i', 1000))
        for k, case in ((0, one), (1, ball), (2, ball)):
            kw = dict(dict(on, dtout=-3), change=begun, nkernel=k, tf='6.3d0', nfew=64, ngravevery=3, gravevtol='1.d-3', ngravbal=1, **dev)
            r = ok('dev', go('dev%d' % k, case[k], **kw))
            must(r[5], 'nobody makes short steps (nkernel=%d)' % k)
            for tag, v in [('SPHGPU_' + v, '1') for v in ('NOFEWLEAD', 'NOENDONE', 'NODTDEV', 'NOSTART', 'NOTREESRC', 'NOGRAVAHEAD', 'NOSORTAHEAD', 'NOOWNEARLY')] + [('STARSMASHER_TREE_NODES', '40')]:
                q = ok(tag, go('%s%d' % (tag, k), case[k], env={tag: v}, **kw))
                must(last(q) == last(r) and q[5] == r[5] and len(q[1]) == len(r[1]), '%s=%s (nkernel=%d) changes the bytes: %d and %d steps, %d and %d of them with short ones' % (tag, v, k, len(q[1]), len(r[1]), q[5], r[5]))
            # the files do not change the run; and without files it is the same when the particles do not stay on the device (there the CPU ends the step of a file, and a long step ends before it)
            p, q = (ok('no files', go('nofiles%d%d' % (k, m), case[k], env=e, **dict(kw, dtout='1.d30'))) for m, e in enumerate(({}, {'SPHGPU_SLOWDRAIN': '1'})))
            must(p[1] == r[1] and p[5] == r[5] and len(r[2]) > len(p[2]) and 'snapshots made from what the device held' in r[4], 'nkernel=%d: the files change the run: %d and %d steps, %d and %d of them with short ones' %
                 (k, len(r[1]), len(p[1]), r[5], p[5]))
            must(last(q) == last(p) and q[5] == p[5] and len(q[1]) == len(p[1]), 'SPHGPU_SLOWDRAIN=1 (nkernel=%d) changes the bytes: %d and %d steps, %d and %d of them with short ones' % (k, len(q[1]), len(p[1]), q[5], p[5]))
        # (visits of the tree that find no room and are made again: so is the end of the step)
        kw = dict(kw, treeacc='0.3d0', nleafgrav=8)
        r, q = (ok('pool', go('pool%d' % m, ball[2], env=dict({'STARSMASHER_TREE_HEAVY': '24'}, **e), **kw)) for m, e in enumerate(({}, {'STARSMASHER_TREE_POOL': '20'})))
        again = len(re.findall('the call is done again', q[0].stdout + q[0].stderr))
        must(again and r[5] and last(q) == last(r), 'visits made again (%d) change the bytes: %d and %d steps, %d and %d of them with short ones' % (again, len(q[1]), len(r[1]), q[5], r[5]))
        # (particles that the device leaves to the CPU, which looks for their smoothing lengths from the same number whether the results are kept on the device or not)
        r, q = (ok('left', go('left%d' % m, ball[2], env=dict({'SPHGPU_FLAGMOD': '7'}, **e), **dict(kw, dtout='1.d30'))) for m, e in enumerate(({}, {'SPHGPU_SLOWDRAIN': '1'})))
        left = [int(v) for v in re.findall(r'particles left to the CPUs: +(\d+)', r[4])]
        must(left and left[0] and r[5] and last(q) == last(r), '%s particles left to the CPUs change the bytes: %d and %d steps, %d and %d of them with short ones' % (left, len(q[1]), len(r[1]), q[5], r[5]))
        restart('devlong', **dict(long, **dev))
        out.append('the bytes are the same on every path of the step, and after a stop')
        a, q = (ok('room', go('room%d' % m, ball[2], first=1e-6, tf='7.d0', nkernel=2, nfew=64, env=dict({'SPHGPU_FEWROOM': '1500'}, **e), **dict(on, **dev))) for m, e in enumerate(({}, {'SPHGPU_NOFEWLEAD': '1'})))
        none = [int(v) for v in re.findall(r'no room for the pairs in (\d+) steps', a[4])]
        must(none and none[0] > 0 and a[5] and a[3] < 1e-2 and last(a) == last(q), 'lists without room: %s steps without it, %d of %d with short ones, the energy moves by %.1e of itself' % (none, a[5], len(a[1]), a[3]))
        out.append('lists that find no room (%d times) make usual steps' % none[0])
        # the device does not go on by itself in some steps: found late, when it has already made the sums of the pairs of the last interval, or early (then the CPU makes them)
        kw = dict(on, nkernel=2, tf='6.6d0', nfew=64, ngravevery=3, gravevtol='1.d-3', ngravbal=1, **dev)
        for name, case in (('one', one[2]), ('ball', ball[2])):
            p, q = (ok('refuse', go('refuse%s%d' % (name, k), case, first=1e-6, env={'SPHGPU_INTREFUSE': str(k)}, **kw)) for k in (-3, 3))
            must(p[5] > 5 and q[5] > 5 and abs(len(p[1]) - len(q[1])) <= 2 and max(p[3], q[3]) < 1e-2, '%s: steps that the CPU ends after short ones: %d and %d steps, %d and %d with short ones, the energy moves by %.1e and %.1e of itself' %
                 (name, len(p[1]), len(q[1]), p[5], q[5], p[3], q[3]))
        # a star just made, whose second step has a gravity that finds no room for its tree and is made again, and does not go on on the device after that: the CPU must not take the first one
        q = ok('again', go('again', tf='0.25d0', nkernel=2, nfew=64, env={'SPHGPU_INTREFUSE': '2', 'STARSMASHER_TREE_NODES': '100'}, **dict(on, **dev)))
        must('it is made again' in q[0].stdout + q[0].stderr and q[3] < 5e-3, 'a gravity made again and not gone on with: the energy moves by %.1e of itself%s' %
             (q[3], '' if 'it is made again' in q[0].stdout + q[0].stderr else ', but the tree had room'))
        # an error of the device in the forces, and in the smoothing lengths, after an interval with short steps: the CPUs go on alone
        for k in (12, 13, -12, -13):
            q = ok('error', go('error%d' % k, one[2], first=1e-6, env={'SPHGPU_ERROR': str(k)}, **kw))
            must('error of CUDA' in q[4] and q[5] and q[3] < 1e-2, 'an error of the device (%d): %d steps, %d with short ones, the energy moves by %.1e of itself%s' % (k, len(q[1]), q[5], q[3], '' if 'error of CUDA' in q[4] else ', and log0.sph does not say it'))
        out.append('the CPU can end every step, and goes on after an error of the device')
        q, z = (ok('nomemory', go('nomemory%d' % m, ball[2], first=1e-6, tf='6.3d0', nkernel=2, nfew=m, env={'SPHGPU_FEWROOM': '0'}, **dict(on, **dev))) for m in (64, 0))
        must(not q[5] and 'has no room for the lists of the short steps' in q[0].stdout + q[0].stderr and last(q) == last(z), 'with a device that has no memory for them the run is not that of nfew=0', q)
    for tag, kw in (('blocks', dict(nblock=1, nvpred=1)), ('nobalance', dict(nheatbal=0)), ('relaxation', dict(nrelax=1, trelax=1.0)), ('floor', dict(hfloor='0.01d0'))) + (() if cpu else (('double', dict(dev, ngpusphprec=0)),)):
        kw = dict(dict(on, tf='6.05d0', dtout='0.05d0', nkernel=2), **kw)
        q = go(tag, one[2], nfew=64, **kw)
        must(q[0].returncode == 0 and re.search('^nfew (is only for|needs the forces).*nfew=0$', q[4], flags=re.M), '%s does not turn nfew off with a line in log0.sph' % tag, q)
        must(last(q) == last(go(tag + '0', one[2], nfew=0, **kw)), '%s turns nfew off, but the run is not that with nfew=0' % tag)
    for tag, kw, say in (('little', dict(nfew=20), 'nfew must be 0 (off), at least 64, or below 0'), ('part', dict(nfew=-4), 'nfew=-k means one particle in k'), ('ratio', dict(nfew=64, fewratio='30.d0'), 'fewratio must be from 1.5 to 16')):
        q = go(tag, tf='1.d0', nkernel=2, **kw)
        must(not q[1] and say in q[0].stdout + q[0].stderr, '%s was not refused with its message' % kw, q)
    out.append('where it cannot be used it is off')
    return 'nfew: ' + '; '.join(out)

def t_hnewton(ctx):
    """hnewton ends the solve of the smoothing lengths at a longer Newton step: the smoothing lengths are as accurate, with other last digits.

    An unrelaxed polytrope with the direct sum for the gravity.  hnewton=0 must give the bytes of the default.  With hnewton=3.d-4 the smoothing lengths after the first step
    differ from those of the default by less than 2.d-6 of themselves (the tolerance of the default) for all the particles, and the energy at the end moves by as much as with the default.
    The bytes must be the same with 1 and 4 threads, and on a GPU with the solve on the CPUs (ngpusph=0) and on the device (ngpusph=1).  A value out of the range is refused.
    """
    if not ctx.exe:
        raise Fail('no executable')
    cpu = ctx.exe.endswith('_cpu_sph')
    base = dict(POLY, n=2000, nrelax=0, tf='0.5d0', dtout='0.5d0', ngpusph=0)
    def go(tag, th=None, **kw):
        d = ctx.dir('hn_%s' % tag)
        p, e = run(ctx.exe, d, np=ctx.np, **dict(dict(base, **({'threads': th} if th else {})), **kw))
        f = sorted(glob.glob(os.path.join(d, 'out*.sph')))
        if p.returncode or not f:
            raise Fail('%s: return code %d, or no dump\n%s' % (tag, p.returncode, (p.stdout + p.stderr)[-800:]))
        E = [float(l.split()[4]) for l in open(e)]
        return open(f[-1], 'rb').read(), f, max(abs(x / E[0] - 1) for x in E)
    a, z, b = go('default'), go('zero', hnewton='0.d0'), go('on', hnewton='3.d-4')
    if a[0] != z[0]:
        raise Fail('hnewton=0 changes a bit of the default')
    if a[0] == b[0]:
        raise Fail('hnewton=3.d-4 changes nothing')
    one = dict(tf='0.012d0', dtout='0.006d0')
    h = [[q[4] for q in read_dump(go(t, **dict(one, **kw))[1][0], full=True)[1]] for t, kw in (('h0', {}), ('h1', dict(hnewton='3.d-4')))]
    far = max(abs(x / y - 1) for x, y in zip(*h))
    if not 0 < far < 2e-6:
        raise Fail('the smoothing lengths differ by up to %.1e of themselves, the tolerance is 2e-6' % far)
    if b[2] > 1.5 * a[2] + 1e-6:
        raise Fail('the energy moves by %.2e, and by %.2e with the default' % (b[2], a[2]))
    out = ['the smoothing lengths differ by %.1e at most, the energy moves by %.1e (%.1e with the default)' % (far, b[2], a[2])]
    if go('threads', th=4, hnewton='3.d-4')[0] != b[0]:
        raise Fail('the result depends on the number of threads')
    out.append('the same bytes with 4 threads')
    if not cpu:
        if go('device', ngpusph=1, hnewton='3.d-4')[0] != b[0]:
            raise Fail('the device (ngpusph=1) does not give the bytes of the CPUs')
        out.append('and on the device')
    for v in ('-1.d-4', '1.d-2'):
        p, e = run(ctx.exe, ctx.dir('hn_bad%s' % v), np=1, **dict(base, hnewton=v))
        if (os.path.exists(e) and os.path.getsize(e) > 0) or 'hnewton must be from 0 to 1.d-3' not in p.stdout + p.stderr:
            raise Fail('hnewton=%s was not refused with its message\n%s' % (v, (p.stdout + p.stderr)[-500:]))
    out.append('values out of the range are refused')
    return 'hnewton: ' + '; '.join(out)

TESTS = {
    'virial':           t_virial,
    'energy':           t_energy,
    'quiet':            t_quiet,
    'ranks':            t_ranks,
    'cpu_gpu':          t_cpu_gpu,
    'block_cpu_gpu':    t_block_cpu_gpu,
    'gpu_hilo':         t_gpu_hilo,
    'gpu_tree':         t_gpu_tree,
    'gravity_auto':     t_gravity_auto,
    'gpu_sph':          t_gpu_sph,
    'h_search':         t_h_search,
    'gpu_search':       t_gpu_search,
    'gpu_many':         t_gpu_many,
    'gpu_forces':       t_gpu_forces,
    'gpu_ranks':        t_gpu_ranks,
    'gpu_resident':     t_gpu_resident,
    'gpu_mixed':        t_gpu_mixed,
    'sph_auto':         t_sph_auto,
    'vdotsm':           t_vdotsm,
    'autotune':         t_autotune,
    'gpu_multidev':     t_gpu_multidev,
    'gpu_hostpath':     t_gpu_hostpath,
    'gpu_integ':        t_gpu_integ,
    'gpu_rebuild':      t_gpu_rebuild,
    'gravity_device':   t_gravity_device,
    'gpu_direct':       t_gpu_direct,
    'gpu_state':        t_gpu_state,
    'gpu_devtree':      t_gpu_devtree,
    'gpu_keep':         t_gpu_keep,
    'gpu_files':        t_gpu_files,
    'gpu_error':        t_gpu_error,
    'gpu_late':         t_gpu_late,
    'gpu_alone':        t_gpu_alone,
    'gravity_every':    t_gravity_every,
    'gravity_balance':  t_gravity_balance,
    'velocity_prediction': t_velocity_prediction,
    'gravity_order':    t_gravity_order,
    'fast_settings':    t_fast_settings,
    'hnewton':          t_hnewton,
    'steep_step':       t_steep_step,
    'heat_balance':     t_heat_balance,
    'tied_particles':   t_tied_particles,
    'few_steps':        t_few_steps,
    'point_mass':       t_point_mass,
    'guard_ngravprocs': t_guard_ngravprocs,
    'startfiles':       t_startfiles,
    'periodic':         t_periodic,
    'periodic_block':   t_periodic_block,
    'guard_periodic':   t_guard_periodic,
    'hdf5_dump':        t_hdf5_dump,
}

# ------------------------------------------------------------------- main ---

class Ctx:
    def __init__(self, base, exe, cpu_exe, np):
        self.base, self.exe, self.cpu_exe, self.np = base, exe, cpu_exe, np
    def dir(self, name):
        d = os.path.join(self.base, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        return d

# These compare an option with the default, need a run without the option that goes wrong, or ask for what the fast settings do not promise (limits of the differences of rounding that
# were measured with the default steps, the exact pull on a black hole in every step): they do not get nfast and nfew from STARSMASHER_TEST_EXTRA, the other entries they do
ALONE = ('fast_settings', 'few_steps', 'gpu_devtree', 'gpu_forces', 'gpu_mixed', 'gpu_rebuild', 'gravity_balance', 'gravity_every', 'gravity_order', 'heat_balance', 'hnewton',
         'point_mass', 'steep_step', 'tied_particles', 'velocity_prediction')
# These compare the SPH of the GPU with that of the CPUs to the last bits: with nfast=1 in STARSMASHER_TEST_EXTRA they get double precision and the tree of the CPUs too
DOUBLE = ('gpu_hostpath', 'gpu_integ', 'gpu_many', 'gpu_multidev', 'gpu_ranks', 'gpu_resident', 'gpu_search', 'gpu_sph', 'h_search', 'vdotsm')

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('names', nargs='*', help='tests to run (default: all)')
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--np', type=int, default=4, help='MPI ranks (default 4)')
    ap.add_argument('--exe', help='use this executable instead of building')
    ap.add_argument('--cpu-exe', help='CPU executable for the cpu_gpu test')
    ap.add_argument('--with-cpu', action='store_true', help='also build the CPU version')
    ap.add_argument('--hdf5', action='store_true',
                    help='build with make HDF5=1, which writes out*.h5 (the hdf5_dump test)')
    ap.add_argument('--keep', action='store_true', help='keep the scratch directory')
    ap.add_argument('--quick', action='store_true',
                    help='use a smaller star, for continuous integration')
    a = ap.parse_args()

    # The assertions are unchanged by --quick; only the particle count is.
    # A 2000-particle polytrope reproduces the virial theorem to the same
    # four figures as a 10000-particle one and takes about a fifteenth of
    # the time, which is the difference between a usable CI job and one
    # nobody waits for.
    if a.quick:
        POLY['n'] = 2000

    if a.list:
        for n, f in TESTS.items():
            print('%-18s %s' % (n, (f.__doc__ or '').strip().split('\n')[0]))
        return 0

    names = a.names or list(TESTS)
    unknown = [n for n in names if n not in TESTS]
    if unknown:
        print('unknown test(s): %s' % ', '.join(unknown)); return 2

    base = tempfile.mkdtemp(prefix='starsmasher-tests-')
    print('scratch: %s' % base)
    try:
        exe = a.exe or build('gpu', base, a.hdf5)
        cpu = a.cpu_exe or (build('cpu', base, a.hdf5) if a.with_cpu else None)
        ctx = Ctx(base, exe, cpu, a.np)
        print('executable: %s' % exe)
        print('ranks: %d\n' % a.np)

        extra = os.environ.get('STARSMASHER_TEST_EXTRA')
        if extra:
            print('in every run: %s\n' % extra)
        width = max(len(n) for n in names)
        failures = skipped = 0
        for n in names:
            sys.stdout.write('%-*s ... ' % (width, n)); sys.stdout.flush()
            t0 = time.time()
            if extra and n in ALONE:
                os.environ['STARSMASHER_TEST_EXTRA'] = ','.join(e for e in extra.split(',') if e.split('=')[0].strip() not in ('nfast', 'nfew'))
            elif n in DOUBLE and 'nfast=1' in (extra or ''):
                os.environ['STARSMASHER_TEST_EXTRA'] = extra + ',ngpusphprec=0,ngravdevtree=0'
            try:
                detail = TESTS[n](ctx)
                print('ok   (%4.1fs)  %s' % (time.time() - t0, detail))
            except Skip as exc:
                skipped += 1
                print('skip (%4.1fs)  %s' % (time.time() - t0, exc))
            except Fail as exc:
                failures += 1
                print('FAIL (%4.1fs)' % (time.time() - t0))
                for line in str(exc).split('\n'):
                    print('    %s' % line)
            except subprocess.TimeoutExpired:
                failures += 1
                print('TIMEOUT')
            except Exception:
                failures += 1
                print('FAIL (%4.1fs)  the test itself went wrong' % (time.time() - t0))
                print('    ' + traceback.format_exc().rstrip().replace('\n', '\n    '))
            finally:
                if extra:
                    os.environ['STARSMASHER_TEST_EXTRA'] = extra
        print('\n%d of %d passed%s' % (len(names) - failures - skipped, len(names),
              ', %d skipped' % skipped if skipped else ''))
        return 1 if failures else 0
    finally:
        if not a.keep:
            shutil.rmtree(base, ignore_errors=True)
        else:
            print('kept: %s' % base)

if __name__ == '__main__':
    sys.exit(main())
