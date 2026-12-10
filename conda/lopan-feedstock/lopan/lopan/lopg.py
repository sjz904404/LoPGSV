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
