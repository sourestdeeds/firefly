"""
The public interface: FitConfig matches firefly(). No network.
"""
import dataclasses
import inspect

import firefly
from firefly.config import FitConfig


def test_fit_config_matches_the_firefly_signature():
    arguments = dict(inspect.signature(firefly.firefly).parameters)
    arguments.pop('targets')
    config = FitConfig()
    assert [f.name for f in dataclasses.fields(FitConfig)] == list(arguments)
    for name, parameter in arguments.items():
        assert getattr(config, name) == parameter.default, name
