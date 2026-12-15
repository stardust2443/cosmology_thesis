import os
import sys

import matplotlib

matplotlib.use("Agg")

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(REPO, "void_analysis", "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)
