"""Test and build only what a change touches.

python check.py                 run the tests of every area that changed since they last passed
python check.py --build         run the generators of every area that changed since they last ran (after the commit)
python check.py --status        say what would run, and run nothing
python check.py AREA ...        these areas only, changed or not (also with --build); "all" for every area
python check.py --accept AREA   record an area as built without building it (also "all")

The guest house has two parts that share no code: the CMU designs with the ground water study, and the older
curved-wall house.  Each area below has its own files, tests and generators.  An area is "changed" when its files
differ from those of its last good run, whoever changed them and in however many commits; the record is .check.json
(git ignored).  Notes (*.md) never cause a build.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(ROOT, '.check.json')
SURVEY = 'site/site_survey.pdf'             # the one file that both parts read

# The CMU part, one area per folder: tests = what pytest gets, parts = how many runs at the same time, build = the generator
CMU = {
    'cmu': dict(tests=['cmu/test_cmu.py'], parts=4, build=['cmu/gen_cmu.py']),
    'cmu2': dict(tests=['cmu2/test_cmu2.py'], parts=8, build=['cmu2/gen_cmu2.py']),
    'cmu-e': dict(tests=['cmu-e/test_cmue.py'], parts=1, build=['cmu-e/gen_cmue.py']),
    'cmu-e-porch': dict(tests=[], parts=1, build=['cmu-e-porch/study.py']),
    'groundwater': dict(tests=['groundwater'], parts=1, build=['groundwater/gen_groundwater.py']),
}
AREAS = {**CMU, 'curved': dict(tests=['tests'], parts=4, build=['gen_all.py'])}
ALWAYS = ['test_areas.py', 'groundwater/test_facts.py']         # a few seconds; they look across the areas

# Files of the curved part that its generators write, and files that nothing is tested against or built from
CURVED_OUTPUTS = ('blend/*.blend', 'opts/*.glb', 'opts/models.js')
NO_AREA = ('check.py', 'test_areas.py', '.gitignore', 'main/', 'ani/', '.claude/')


def area_of(path):
    """The area a file belongs to, or None.  path: from the root, with forward slashes."""
    import fnmatch
    top = path.split('/')[0]
    if top in CMU and '/' in path:
        return None if path.startswith(top + '/out/') else top
    if path.startswith(NO_AREA) or any(fnmatch.fnmatch(path, p) for p in CURVED_OUTPUTS):
        return None
    return 'curved'


def _git(*args):
    return subprocess.run(['git', *args], cwd=ROOT, capture_output=True, check=True).stdout.decode('utf8')


def files():
    """{area: files}: what git tracks, and new Python files it does not track yet."""
    new = [f for f in _git('ls-files', '-z', '-o', '--exclude-standard').split('\0') if f.endswith('.py')]
    out = {a: {SURVEY} for a in AREAS}
    for f in filter(None, _git('ls-files', '-z').split('\0') + new):
        a = area_of(f)
        if a:
            out[a].add(f)
    return out


def stamp(area, what, paths):
    """One number for the files that the tests, or the build, of an area depend on."""
    paths = {p for p in paths if not p.endswith('.md')}
    if what == 'tests' and area in CMU:                         # their tests read the notes too, the git-ignored ones included
        for folder in (area, area + '/notes'):
            if os.path.isdir(os.path.join(ROOT, folder)):
                paths |= {f'{folder}/{f}' for f in os.listdir(os.path.join(ROOT, folder)) if f.endswith('.md')}
    h = hashlib.sha256(sys.version.encode())
    for p in sorted(paths):
        try:
            with open(os.path.join(ROOT, p), 'rb') as f:
                h.update(p.encode() + b'\0' + hashlib.sha256(f.read().replace(b'\r\n', b'\n')).digest())
        except FileNotFoundError:
            pass
    return h.hexdigest()


def read_record():
    try:
        with open(RECORD, encoding='utf8') as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def record(area, what, value):
    r = read_record()
    r.setdefault(area, {})[what] = value
    with open(RECORD, 'w', encoding='utf8') as f:
        json.dump(r, f, indent=1, sort_keys=True)


def split(area):
    """The pytest arguments of an area in parts that run at the same time."""
    spec = AREAS[area]
    if spec['parts'] == 1:
        return [spec['tests']]
    if area == 'curved':
        # files that write the real drawings stay together: two of them at once could mix up a file
        every = sorted(f for f in os.listdir(os.path.join(ROOT, 'tests')) if f.startswith('test_') and f.endswith('.py'))
        writes = [f for f in every if _writes_drawings(os.path.join(ROOT, 'tests', f))]
        rest = [f for f in every if f not in writes]
        n = spec['parts'] - 1
        groups = [writes] + [rest[i::n] for i in range(n)]
        return [[f'tests/{f}' for f in g] for g in groups if g]
    r = subprocess.run([sys.executable, '-m', 'pytest', '--collect-only', '-q', *spec['tests']], cwd=ROOT, capture_output=True, text=True)
    ids = [line.strip() for line in r.stdout.splitlines() if '::' in line]
    if r.returncode or not ids:
        return [spec['tests']]                                  # let the normal run show what is wrong
    return [ids[i::spec['parts']] for i in range(spec['parts'])]


def _writes_drawings(path):
    with open(path, encoding='utf8') as f:
        text = f.read()
    return any(w in text for w in ('regenerate', 'generate_svg(', '/api/generate'))


def run(name, cmd):
    """Run one command; (name, ok, seconds, last lines of its output)."""
    t = time.time()
    r = subprocess.run([sys.executable, *cmd], cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, encoding='utf8', errors='replace')
    return name, r.returncode == 0, time.time() - t, r.stdout


def pytest_args(args):
    """The command line of Windows is short: a list of tests goes through a file."""
    if sum(map(len, args)) < 8000:
        return ['-m', 'pytest', '-q', *args]
    import tempfile
    fd, path = tempfile.mkstemp(prefix='check_', suffix='.txt')
    with os.fdopen(fd, 'w', encoding='utf8') as f:
        f.write('\n'.join(args))
    return ['-m', 'pytest', '-q', '@' + path]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('areas', nargs='*', metavar='AREA', help=', '.join(AREAS) + ' or all')
    ap.add_argument('--build', action='store_true', help='generators instead of tests')
    ap.add_argument('--status', action='store_true', help='only say what would run')
    ap.add_argument('--accept', action='store_true', help='record the areas as built, build nothing')
    a = ap.parse_args(argv)
    wrong = [x for x in a.areas if x not in AREAS and x != 'all']
    if wrong or (a.accept and not a.areas):
        ap.error(f'areas: {", ".join(AREAS)}, all')
    named = list(AREAS) if 'all' in a.areas else a.areas
    owned, known = files(), read_record()

    if a.accept:
        for area in named:
            record(area, 'build', stamp(area, 'build', owned[area]))
            print(f'{area}: recorded as built')
        return 0

    todo = {}
    for what in (('tests', 'build') if a.status else ('build',) if a.build else ('tests',)):
        now = {x: stamp(x, what, owned[x]) for x in AREAS}
        todo[what] = {x: now[x] for x in AREAS if (x in named if named else known.get(x, {}).get(what) != now[x])
                      and (AREAS[x]['tests'] or what == 'build')}
    if a.status:
        for what, areas in todo.items():
            print(f'{what}: {", ".join(areas) or "nothing to do"}')
        return 0

    what = 'build' if a.build else 'tests'
    jobs = []                                                   # (area, command)
    if a.build:
        for x in todo[what]:
            if x in CMU and _git('status', '--porcelain', '--untracked-files=no', '--', x, f':(exclude){x}/out'):
                print(f'{x}: has changes that are not committed; its sheets will carry a + after the version')
            jobs.append((x, AREAS[x]['build']))
    else:
        jobs.append(('always', pytest_args(ALWAYS)))
        with ThreadPoolExecutor() as pool:
            for x, parts in zip(todo[what], pool.map(split, todo[what])):
                jobs += [(x, pytest_args(p)) for p in parts]
    print(f'{what}: {", ".join(todo[what]) or "no area changed"}', flush=True)

    good = {}
    with ThreadPoolExecutor(max_workers=max(1, min(10, (os.cpu_count() or 4) // 2))) as pool:
        for name, ok, secs, text in pool.map(lambda j: run(*j), jobs):
            good[name] = good.get(name, True) and ok
            last = [s for s in text.splitlines() if s.strip()][-1:]
            print(f'  {"ok    " if ok else "FAILED"} {name:12} {secs:5.0f} s   {last[0][:110] if last else ""}', flush=True)
            if not ok:
                print('\n'.join('      ' + s for s in text.splitlines()[-60:]), flush=True)
    for x, before in todo[what].items():
        if good.get(x):
            if stamp(x, what, files()[x]) == before:
                record(x, what, before)
            else:
                print(f'  {x}: its files changed during the run; run again')
    return 0 if all(good.values()) else 1


if __name__ == '__main__':
    sys.exit(main())
