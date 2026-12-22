# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""The browser demo reimplements the model in JavaScript. Hold it to the Python one."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from steamdrop import Surface, Wall

node = shutil.which("node")
pytestmark = pytest.mark.skipif(not node, reason="needs node")
DEMO = Path(__file__).parent.parent / "demo/wall.js"


def js(code: str):
    run = subprocess.run([node, "-e", f"const T=require({json.dumps(str(DEMO))});{code}"], capture_output=True, text=True, check=True)
    return json.loads(run.stdout)


def test_single_drop_physics_is_identical():
    got = js("const s=T.surface({subcooling:3,advancing:110,receding:92,sites:1e9});"
             "console.log(JSON.stringify([s.critical,s.departure,s.a1,s.a2,s.a3,s.cap,s.film(0.1),s.rose(1e-4)]))")  # fmt: skip
    s = Surface(subcooling=3, advancing_deg=110, receding_deg=92, sites=1e9)
    want = [s.critical_radius, s.departure_radius, *s.growth, s.cap, s.film_flux(0.1), s.rose_distribution(1e-4)]
    assert got == pytest.approx(want, rel=1e-5)


def test_whole_wall_agrees_statistically():
    """Different random sites, so compare averages over several walls."""
    got = js("const o=[];for(let k=1;k<7;k++){const s=T.surface({advancing:91.5,receding:88.5,sites:1e8});"
             "const w=new T.Wall(s,6*s.departure,k);while(w.time<120)w.step();const a=w.condensed,t=w.time;"
             "while(w.time<500)w.step();o.push([w.flux(w.condensed-a,w.time-t),w.slid,(w.shed+w.held())/w.condensed-1])}"
             "console.log(JSON.stringify(o))")  # fmt: skip
    q, slid, imbalance = np.array(got).T
    s = Surface(sites=1e8, advancing_deg=91.5, receding_deg=88.5)
    ref = []
    for seed in range(6):
        w = Wall(s, 6 * s.departure_radius, seed=seed)
        w.run(120)
        ref.append(w.run(380)[0].heat_flux)
    assert np.mean(q) == pytest.approx(np.mean(ref), rel=0.05)
    assert slid.min() > 3 and np.abs(imbalance).max() < 1e-10
