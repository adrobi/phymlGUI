"""Registered engines, by key."""
from typing import Dict

from .base import Engine
from .iqtree import IqTree
from .phyml import PhyML
from .raxml import Raxml
from .phyrust import PhyRust

ENGINES: Dict[str, Engine] = {'phyml': PhyML(), 'iqtree': IqTree(), 'raxml': Raxml(),
                              'phyrust': PhyRust()}
