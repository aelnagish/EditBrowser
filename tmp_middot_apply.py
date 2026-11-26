"""Apply (file, line, old, new) by the exact old line, from the repo root.
python3 tmp_middot_apply.py patch.json [--write]. Lines not found are listed."""
import ast, hashlib, json, sys
rows = json.load(open(sys.argv[1], encoding="utf-8"))
write = "--write" in sys.argv
by = {}
for f, i, a, b in rows:
    by.setdefault(f, []).append((i, a, b))
for f, pairs in sorted(by.items()):
    try:
        src = open(f, encoding="utf-8").read()
    except OSError as e:
        print("MISSING FILE", f, e)
        continue
    lines = src.split("\n")
    miss, done = [], 0
    for i, a, b in pairs:
        hit = [k for k, x in enumerate(lines) if x == a]
        if not hit:
            if not any(x == b for x in lines):
                miss.append((i, a.strip()[:110]))
            continue
        for k in hit:
            lines[k] = b
            done += 1
    new = "\n".join(lines)
    try:
        ast.parse(new)
    except SyntaxError as e:
        print("SYNTAX, not written", f, e)
        continue
    if write and new != src:
        open(f, "w", encoding="utf-8").write(new)
    print("ok" if not miss else "PART", f, done, "lines", hashlib.md5(new.encode("utf-8")).hexdigest())
    for m in miss:
        print("   not found:", m)
