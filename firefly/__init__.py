#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
                                        
                     (                   (     (        
                     )\ )  (   (      (  )\ )  )\ (     
                    (()/(  )\  )(    ))\(()/( ((_))\ )  
                     /(_))((_)(()\  /((_)/(_)) _ (()/(  
                    (_) _| (_) ((_)(_)) (_) _|| | )(_)) 
                     |  _| | || '_|/ -_) |  _|| || || | 
                     |_|   |_||_|  \___| |_|  |_| \_, | 
                                                  |__/  

                  A data retriever for use with TransitFit.

Firefly fits exoplanet transit light curves from TESS and JWST with TransitFit.

    >>> from firefly import firefly
    >>> firefly('wasp43b')                              # TESS
    >>> firefly('wasp39b', mission=['tess', 'jwst'])    # joint fit
    >>> q = Queue(); q.add('wasp43b'); q.add('wasp39b', mission='jwst'); q.run()      # several planets

Public functions: firefly, priors, mast, tess, tess_candidate, gen_tess, oc,
oc_fold, period_change, velocities and Queue. docs/adr/ records why the code is organised as it is.

@author: Stephen Charles
"""

name = 'firefly'
__version__ = '0.68.0'

from .auto_retrieval import firefly
from .planet_queue import Queue
from .prior.archive import tess, tess_candidate, gen_tess
from .prior.builder import priors
from .analysis.period_change import period_change
from .plotting import oc, oc_fold
from .discovery import mast
from .missions.hst_reduction import reduce_hst
from .radial.velocities import velocities
