# This file was automatically created by FeynRules 2.3.49
# Mathematica version: 14.3.0 for Mac OS X ARM (64-bit) (July 8, 2025)
# Date: Thu 26 Nov 2026 23:10:38


from __future__ import division
from .object_library import all_particles, Particle
from . import parameters as Param

from . import propagators as Prop

phi = Particle(pdg_code = 9000001,
               name = 'phi',
               antiname = 'phi',
               spin = 1,
               color = 1,
               mass = Param.ml,
               width = Param.ZERO,
               texname = 'phi',
               antitexname = 'phi',
               charge = 0)

hh = Particle(pdg_code = 9000002,
              name = 'hh',
              antiname = 'hh',
              spin = 1,
              color = 1,
              mass = Param.MH,
              width = Param.ZERO,
              texname = 'hh',
              antitexname = 'hh',
              charge = 0)

