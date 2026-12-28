#!/usr/bin/env python3
r"""Check that every program / log named in \tw{...} in the paper exists in the repository.
Usage (from the repository root):  python3 check_paths.py paper/brace-daykin-threshold.tex
Full paths must exist (wildcards must match); bare file names must match a file of that name somewhere."""
import os, re, sys, glob
tex = open(sys.argv[1]).read().replace('\\allowbreak ', '').replace('\\allowbreak', '')
root = sys.argv[2] if len(sys.argv) > 2 else '.'
names = {}
for d, _, fs in os.walk(root):
    for f in fs: names.setdefault(f, []).append(d)
import fnmatch
nfull = nbare = nother = 0; missing = []
for tok in sorted(set(re.findall(r'\\tw\{([^{}]*)\}', tex))):
    t = tok.replace('\\_', '_').split(' ')[0]
    if '$' in t: nother += 1; continue
    if '/' in t:
        nfull += 1
        if not glob.glob(os.path.join(root, t)): missing.append(t)
    elif re.search(r'\.(py|log|cpp|jsonl|out|sh)$|\*', t):
        nbare += 1
        if not any(fnmatch.fnmatch(n, t) for n in names): missing.append(t)
    else: nother += 1
print('paths with directory: %d, bare file names: %d, other identifiers (flags, function names, run names): %d' % (nfull, nbare, nother))
print('MISSING: %s' % (missing if missing else 'none'))
sys.exit(1 if missing else 0)
