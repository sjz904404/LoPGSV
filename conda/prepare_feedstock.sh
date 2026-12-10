#!/bin/bash
# Build the conda package from the tool sources.
#
#   ./prepare_feedstock.sh          -> regenerate the feedstock source tree
#   conda-build lopan-feedstock     -> build the .conda package
#
# The tool sources are the single source of truth. This script copies them
# into the layout a python package needs:
#
#   <tool dir>/                ->  lopan-feedstock/lopan/lopan/
#     lopg      (entry point)   ->    lopan/lopg_main.py
#     *.py
#
# The tool directory is located automatically, so the script works both in
# the git repository (the tool files sit in the repository root) and in a
# release tree (the tool files sit in release/LoPanSV/).
#
# `lopg` is renamed to `lopg_main.py` because it is imported as a module of
# the `lopan` package. Its same-directory imports (import config, import
# parallel, ...) keep working: lopan/lopg.py puts the package directory on
# sys.path before loading it.

set -e

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FEEDSTOCK="$HERE/lopan-feedstock"

if [ -f "$HERE/../lopg" ]; then
    TOOLS="$HERE/.."                       # git repository layout
elif [ -f "$HERE/../LoPanSV/lopg" ]; then
    TOOLS="$HERE/../LoPanSV"               # release tree layout
else
    echo "cannot find the tool sources (looked for lopg next to $HERE)" >&2
    exit 1
fi

echo "==> tool sources: $TOOLS"

echo "==> cleaning the feedstock source tree"
rm -rf "$FEEDSTOCK/lopan/lopan"
mkdir -p "$FEEDSTOCK/lopan/lopan"

echo "==> copying the tool sources"
for f in __init__.py config.py platform_profile.py leadprov.py cluster.py sv.py \
         postprocessing.py consensus.py vcf.py parallel.py snf.py util.py \
         sv_pangenome_filter.py sv_signature_fasta_direct.py \
         subpath_locator.py subpath_judge.py; do
    cp "$TOOLS/$f" "$FEEDSTOCK/lopan/lopan/$f"
done

# the entry point becomes a module of the package
cp "$TOOLS/lopg" "$FEEDSTOCK/lopan/lopan/lopg_main.py"

cp "$TOOLS/LICENSE" "$FEEDSTOCK/lopan/LICENSE"
cp "$TOOLS/README.md" "$FEEDSTOCK/lopan/README.md"

echo "==> writing the launcher"
cat > "$FEEDSTOCK/lopan/lopan/lopg.py" <<'PYEOF'
"""Command line entry point of LoPanSV (installed launcher).

The tool modules live next to this launcher in the package directory, and
they import each other by plain module name (``import config``). The
package directory is therefore put on the import path before the real
entry point is loaded.
"""

import os
import sys


def main():
    import lopan
    package_dir = os.path.dirname(os.path.abspath(lopan.__file__))
    if package_dir not in sys.path:
        sys.path.insert(0, package_dir)
    import lopg_main
    lopg_main.main()


if __name__ == '__main__':
    main()
PYEOF

echo "==> writing pyproject.toml"
cat > "$FEEDSTOCK/lopan/pyproject.toml" <<'TOMLEOF'
[build-system]
requires = ["setuptools>=61"]
build-backend = "setuptools.build_meta"

[project]
name = "lopan"
version = "1.0"
description = "Low-depth pangenome-based structural variant caller"
readme = "README.md"
requires-python = ">=3.9"
license = { file = "LICENSE" }

[project.urls]
Homepage = "https://github.com/sjz904404/LoPGSV"
Documentation = "https://github.com/sjz904404/LoPGSV#readme"

[tool.setuptools]
packages = ["lopan"]
TOMLEOF

echo
echo "==> the feedstock source tree is ready"
find "$FEEDSTOCK" -type f | sort
