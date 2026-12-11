"""Configuration pytest pour double-pendulum.

Insère la racine du dépôt dans sys.path pour pouvoir importer pendule.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
