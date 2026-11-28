"""In place, from the repo root: "Show blocks" once in the edited track's right-click
menu (not again in its Track submenu)."""
import ast, hashlib, sys
f = "genomebrowser/widgets/team_more.py"
old = '''            if repo is not None and repo.remote and self.blocks(repo) is not None:
                act = menu.addAction("Show blocks")
'''
new = '''            # not a second time: inside the track's right-click menu, the menu above
            # this "Track" submenu has Show blocks already (qian 2026-11-27)
            outer = menu.parentWidget()
            twice = outer is not None and hasattr(outer, "actions") and any(
                a.text() == "Show blocks" for a in outer.actions())
            if repo is not None and repo.remote and self.blocks(repo) is not None \\
                    and not twice:
                act = menu.addAction("Show blocks")
'''
s = open(f, encoding="utf-8").read()
assert s.count(old) == 1, "not found"
s = s.replace(old, new)
ast.parse(s)
if "--write" in sys.argv:
    open(f, "w", encoding="utf-8").write(s)
print("ok", f, hashlib.md5(s.encode("utf-8")).hexdigest())
