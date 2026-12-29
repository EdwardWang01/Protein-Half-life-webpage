"""Stamp index.html with a version, so a browser never mixes files from two releases.

GitHub Pages lets browsers reuse each file for ten minutes. After an update, a returning
visitor could get the new app.js with an old cached data file, and the page would break.
index.html therefore asks for `app.js?v=VERSION` and `style.css?v=VERSION`, and app.js passes
its own version on to every data file it fetches. A new version is a new address, so nothing
cached under the old one is used.

The version is a hash of app.js, style.css and everything in data/, so it changes exactly when
one of them does. Run this last, before committing.

    python -I pipeline/stamp_version.py            rewrite index.html
    python -I pipeline/stamp_version.py --check    change nothing; exit 1 if out of date
"""
import hashlib
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent


def version():
    files = [ROOT / "app.js", ROOT / "style.css"]
    files += [p for p in (ROOT / "data").rglob("*") if p.is_file()]
    h = hashlib.sha256()
    for p in sorted(files, key=lambda p: p.relative_to(ROOT).as_posix()):
        # Git may switch line endings in the working copy; that is not a change of content.
        body = p.read_bytes().replace(b"\r\n", b"\n")
        h.update(f"{p.relative_to(ROOT).as_posix()}\0{len(body)}\0".encode())
        h.update(body)
    return h.hexdigest()[:10]


def main():
    index = ROOT / "index.html"
    old = index.read_bytes().decode("utf-8")
    v = version()
    new, n = re.subn(r'((?:src|href)="(?:app\.js|style\.css))(?:\?v=\w*)?"', rf'\g<1>?v={v}"', old)
    if n != 2:
        sys.exit(f"expected app.js and style.css once each in index.html, found {n} references")
    if "--check" in sys.argv[1:]:
        if new != old:
            sys.exit("index.html is out of date: run python -I pipeline/stamp_version.py")
        print(f"version {v} is current")
        return
    if new != old:
        index.write_bytes(new.encode("utf-8"))
    print(f"version {v}" + ("" if new != old else " (unchanged)"))


if __name__ == "__main__":
    main()
