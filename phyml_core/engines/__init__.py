"""Registered engines, by key."""
from typing import Dict

from .base import Engine
from .iqtree import IqTree
from .phyml import PhyML
from .raxml import Raxml

ENGINES: Dict[str, Engine] = {'phyml': PhyML(), 'iqtree': IqTree(), 'raxml': Raxml()}
