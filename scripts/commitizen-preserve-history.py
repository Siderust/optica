"""Keep published changelog text intact; only Commitizen generates the new entry."""
import os
import re
import subprocess
from pathlib import Path

path = Path("CHANGELOG.md")
new = os.environ["CZ_PRE_NEW_VERSION"]
previous = subprocess.check_output(["git", "show", "HEAD:CHANGELOG.md"], text=True)
generated = path.read_text()
heading = re.compile(r"^## \[" + re.escape(new) + r"\][^\n]*$", re.M)
match = heading.search(generated)
if match is None:
    raise SystemExit("Commitizen did not generate the new version heading")
next_heading = re.search(r"^## ", generated[match.end():], re.M)
end = match.end() + next_heading.start() if next_heading else len(generated)
entry = generated[match.start():end].rstrip()
if heading.search(previous):
    raise SystemExit("New version already present in changelog")
published = re.search(r"^## \[\d+\.\d+\.\d+", previous, re.M)
if not published:
    raise SystemExit("No published changelog heading found; review migration")
path.write_text(previous[:published.start()] + entry + "\n\n" + previous[published.start():])
