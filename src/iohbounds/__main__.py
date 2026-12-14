"""``python -m iohbounds``: the command-line interface (see :mod:`iohbounds.cli`)."""
import sys

from .cli import main

sys.exit(main())
