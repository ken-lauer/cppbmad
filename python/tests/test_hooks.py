"""Tests for the hand-written Bmad tracking hooks (``pybmad.bmad.hooks``).

Only the hooks that can be triggered from a plain single-particle / single-bunch
track through a simple lattice are exercised here. ``wall_hit_handler_custom``
(needs a Runge-Kutta wall intersection) and ``track1_wake`` (needs wakefields) are
not covered.
"""

from __future__ import annotations

import logging
import os
import pathlib
import subprocess
import sys

import numpy as np
import pybmad
import pytest
from conftest import TESTS_ROOT
from pybmad import bmad

logger = logging.getLogger(__name__)

LAT_FILE = TESTS_ROOT / "data" / "wall_generator" / "lat.bmad"

ALL_HOOKS = (
    "time_runge_kutta_periodic_kick",
    "track1_bunch",
    "track1_custom",
    "track_many",
    "track1_postprocess",
    "track1_preprocess",
    "track1_spin_custom",
    "track1_wake",
    "wall_hit_handler_custom",
)


@pytest.fixture(autouse=True)
def clear_hooks():
    """Restore global state (hooks + ``bmad_com``) after each test.

    Hooks and ``bmad_com`` are process-global singletons, so a test that installs
    a hook or flips e.g. ``spin_tracking_on`` would otherwise leak into every
    later test.
    """
    spin_tracking_on = pybmad.get_bmad_com().spin_tracking_on
    yield
    for name in ALL_HOOKS:
        setattr(bmad.hooks, name, None)
    pybmad.get_bmad_com().spin_tracking_on = spin_tracking_on


@pytest.fixture
def lat() -> pybmad.LatStruct:
    res = pybmad.bmad_parser(str(LAT_FILE))
    assert not res.err_flag
    return res.lat


def make_orbit(lat: pybmad.LatStruct, x: float = 1e-4) -> pybmad.CoordStructAlloc1D:
    """Build a fresh, initialized orbit array for ``lat``'s root branch."""
    branch = lat.branch[0]
    orbit = pybmad.CoordStruct.new_array1d(0)
    pybmad.reallocate_coord(orbit, lat, 0)
    pybmad.init_coord(orbit[0], [x, 0, 0, 0, 0, 0], branch.ele[0], pybmad.DOWNSTREAM_END)
    pybmad.lattice_bookkeeper(lat)
    return orbit


def make_bunch(lat: pybmad.LatStruct, x: float = 1e-4) -> pybmad.BunchStruct:
    branch = lat.branch[0]
    bunch = pybmad.BunchStruct()
    bunch.particle.resize(1)
    pybmad.init_coord(bunch.particle[0], [x, 0, 0, 0, 0, 0], branch.ele[0], pybmad.DOWNSTREAM_END)
    bunch.n_live = 1
    return bunch


def test_track1_postprocess_fires_with_live_proxies(lat):
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    seen = []

    def hook(
        start_orb: pybmad.CoordStruct,
        ele: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        end_orb: pybmad.CoordStruct,
    ) -> None:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(end_orb, pybmad.CoordStruct)
        logger.info(f"\nHook: {start_orb=} {ele=} {param=} {end_orb=}")
        seen.append((ele.name, float(end_orb.vec[0])))

    bmad.hooks.track1_postprocess = hook
    result = pybmad.track1(orbit[0], branch.ele[1], branch.param)

    assert len(seen) == 1
    assert seen[0][0] == branch.ele[1].name
    assert seen[0][1] == pytest.approx(float(result.end_orb.vec[0]))


def test_assignment_readback_and_none_clears(lat):
    """The property reads back the current callable and clears when set to None."""
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    calls = []

    def postprocess_hook(*_):
        calls.append(1)

    assert bmad.hooks.track1_postprocess is None
    bmad.hooks.track1_postprocess = postprocess_hook
    assert bmad.hooks.track1_postprocess is postprocess_hook

    pybmad.track1(orbit[0], branch.ele[1], branch.param)
    assert len(calls) == 1

    bmad.hooks.track1_postprocess = None
    assert bmad.hooks.track1_postprocess is None
    pybmad.track1(orbit[0], branch.ele[1], branch.param)
    assert len(calls) == 1


@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
def test_exception_in_hook_does_not_crash(lat):
    """A raising callback is reported, not propagated into Fortran."""
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    calls = []

    def hook(
        start_orb: pybmad.CoordStruct,
        ele: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        end_orb: pybmad.CoordStruct,
    ) -> None:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(end_orb, pybmad.CoordStruct)
        logger.info("\nHook: %s %s %s %s", start_orb, ele, param, end_orb)
        calls.append(1)
        raise ValueError("intentional")

    bmad.hooks.track1_postprocess = hook
    result = pybmad.track1(orbit[0], branch.ele[1], branch.param)  # must not crash
    assert len(calls) == 1
    assert result.end_orb is not None


def test_track1_preprocess_fires_and_optional_track_is_none(lat):
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    seen = []

    def hook(
        start_orb: pybmad.CoordStruct,
        ele: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        err_flag: bool,
        finished: bool,
        radiation_included: bool,
        track: pybmad.TrackStruct | None,
    ) -> None:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(err_flag, bool)
        assert isinstance(finished, bool)
        assert isinstance(radiation_included, bool)
        assert track is None or isinstance(track, pybmad.TrackStruct)
        logger.info(
            f"\nHook: {start_orb=} {ele=} {param=} {err_flag=} {finished=} {radiation_included=} {track=}"
        )
        seen.append((ele.name, track))

    bmad.hooks.track1_preprocess = hook
    pybmad.track1(orbit[0], branch.ele[1], branch.param)

    assert len(seen) == 1
    assert seen[0][1] is None  # `track` argument was absent


def test_track1_preprocess_none_return_does_not_abort_tracking(lat):
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    pre, post = [], []

    def preprocess(
        start_orb: pybmad.CoordStruct,
        ele: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        err_flag: bool,
        finished: bool,
        radiation_included: bool,
        track: pybmad.TrackStruct | None,
    ) -> None:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(err_flag, bool)
        assert isinstance(finished, bool)
        assert isinstance(radiation_included, bool)
        assert track is None or isinstance(track, pybmad.TrackStruct)
        logger.info(
            f"\npre: {start_orb=} {ele=} {param=} {err_flag=} {finished=} {radiation_included=} {track=}"
        )
        pre.append(ele.name)

    def postprocess(
        start_orb: pybmad.CoordStruct,
        ele: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        end_orb: pybmad.CoordStruct,
    ) -> None:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(end_orb, pybmad.CoordStruct)
        logger.info(f"\npost: {start_orb=} {ele=} {param=} {end_orb=}")
        post.append(ele.name)

    bmad.hooks.track1_preprocess = preprocess
    bmad.hooks.track1_postprocess = postprocess
    pybmad.track1(orbit[0], branch.ele[1], branch.param)

    assert pre == [branch.ele[1].name]
    assert post == [branch.ele[1].name]


def test_track1_custom_replaces_tracking_and_writes_back(lat):
    """A custom-tracking element routes track1 through the hook; the orbit proxy
    is inout, so mutating it propagates back into the track1 result."""
    branch = lat.branch[0]
    ele = branch.ele[1]
    ele.tracking_method = pybmad.CUSTOM
    orbit = make_orbit(lat)

    def hook(
        orb: pybmad.CoordStruct,
        e: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        err_flag: bool,
        finished: bool,
        track: pybmad.TrackStruct | None,
    ) -> tuple[bool, bool]:
        assert isinstance(orb, pybmad.CoordStruct)
        assert isinstance(e, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(err_flag, bool)
        assert isinstance(finished, bool)
        assert track is None or isinstance(track, pybmad.TrackStruct)
        logger.info(f"\nHook: {orb=} {e=} {param=} {err_flag=} {finished=} {track=}")
        orb.vec[0] = 0.00123  # this element "tracked" the particle to here
        return (False, True)  # err_flag=False, finished=True (hook did the tracking)

    bmad.hooks.track1_custom = hook
    result = pybmad.track1(orbit[0], ele, branch.param)

    assert float(result.end_orb.vec[0]) == pytest.approx(0.00123)


@pytest.mark.parametrize(
    "returned",
    [(False, True), (np.False_, np.True_), (0, 1), [False, True]],
    ids=["bool", "numpy-bool", "int", "list"],
)
def test_track1_custom_accepts_truthy_return_values(lat, returned):
    branch = lat.branch[0]
    ele = branch.ele[1]
    ele.tracking_method = pybmad.CUSTOM
    orbit = make_orbit(lat)

    def hook(orb, *_):
        orb.vec[0] = 0.00123
        return returned

    bmad.hooks.track1_custom = hook
    result = pybmad.track1(orbit[0], ele, branch.param)

    assert not result.err_flag
    assert float(result.end_orb.vec[0]) == pytest.approx(0.00123)


@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
def test_track1_preprocess_exception_sets_err_flag(lat):
    """A raising preprocess hook must abort the element, not track it as if nothing happened."""
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    post = []

    def preprocess(*_):
        raise ZeroDivisionError("intentional")

    bmad.hooks.track1_preprocess = preprocess
    bmad.hooks.track1_postprocess = lambda *_: post.append(1)
    result = pybmad.track1(orbit[0], branch.ele[1], branch.param)

    assert result.err_flag
    assert post == []


@pytest.mark.parametrize("returned", [None, "stop_time"])
def test_time_runge_kutta_periodic_kick_fires(lat, returned):
    """Bmad passes the constants true_int$/false_int$ as `init_needed`; the hook must
    not write back into them (that segfaulted)."""
    branch = lat.branch[0]
    ele = branch.ele[1]
    ele.tracking_method = pybmad.TIME_RUNGE_KUTTA
    orbit = make_orbit(lat)
    calls = []

    def hook(orb, _ele, _param, stop_time, init_needed):
        assert isinstance(orb, pybmad.CoordStruct)
        assert isinstance(stop_time, float)
        calls.append(init_needed)
        return stop_time if returned == "stop_time" else None

    bmad.hooks.time_runge_kutta_periodic_kick = hook
    result = pybmad.track1(orbit[0], ele, branch.param)

    assert not result.err_flag
    assert calls[0] == 1


def test_track1_spin_custom_fires(lat):
    branch = lat.branch[0]
    ele = branch.ele[1]
    pybmad.get_bmad_com().spin_tracking_on = True
    ele.spin_tracking_method = pybmad.CUSTOM
    orbit = make_orbit(lat)
    seen = []

    def hook(
        start_orb: pybmad.CoordStruct,
        e: pybmad.EleStruct,
        param: pybmad.LatParamStruct,
        end_orb: pybmad.CoordStruct,
        err_flag: bool,
        make_quaternion: bool | None,
    ) -> bool:
        assert isinstance(start_orb, pybmad.CoordStruct)
        assert isinstance(e, pybmad.EleStruct)
        assert isinstance(param, pybmad.LatParamStruct)
        assert isinstance(end_orb, pybmad.CoordStruct)
        assert isinstance(err_flag, bool)
        assert make_quaternion is None or isinstance(make_quaternion, bool)
        logger.info(f"\nHook: {start_orb=} {e=} {param=} {end_orb=} {err_flag=} {make_quaternion=}")
        seen.append((e.name, make_quaternion))
        return False  # err_flag

    bmad.hooks.track1_spin_custom = hook
    pybmad.track1(orbit[0], ele, branch.param)

    assert len(seen) == 1
    assert seen[0][0] == ele.name


def test_track_many_receives_live_coord_array_view(lat):
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    captured = {}

    def hook(
        finished: bool,
        lat_: pybmad.LatStruct,
        orbit_: pybmad.CoordStructArray1D,
        ix_start: int,
        ix_end: int,
        direction: int,
        ix_branch: int | None,
        track_state: int | None,
    ) -> bool:
        assert isinstance(finished, bool)
        assert isinstance(lat_, pybmad.LatStruct)
        assert isinstance(orbit_, pybmad.CoordStructArray1D)
        assert isinstance(ix_start, int)
        assert isinstance(ix_end, int)
        assert isinstance(direction, int)
        assert ix_branch is None or isinstance(ix_branch, int)
        assert track_state is None or isinstance(track_state, int)
        logger.info(
            f"\nHook: {finished=} {lat_=} {orbit_=} {ix_start=} {ix_end=} {direction=} {ix_branch=} {track_state}"
        )
        captured["n"] = len(orbit_)
        captured["start_x"] = float(orbit_[0].vec[0])
        captured["use_name"] = lat_.use_name
        captured["ix_branch"] = ix_branch
        return False  # not finished: let Bmad do the actual tracking

    bmad.hooks.track_many = hook
    pybmad.track_many(lat, orbit.view(), 0, branch.n_ele_track, 1)

    assert captured["n"] == branch.n_ele_track + 1
    assert captured["start_x"] == pytest.approx(1e-4)
    assert captured["use_name"] == lat.use_name
    assert captured["ix_branch"] is None  # optional argument was absent


def test_track_many_hook_reports_track_state(lat):
    branch = lat.branch[0]
    orbit = make_orbit(lat)
    bmad.hooks.track_many = lambda *_: (True, 1)

    track_state = pybmad.track_many(lat, orbit.view(), 0, branch.n_ele_track, 1)

    assert track_state == 1


def test_track1_bunch_fires(lat):
    branch = lat.branch[0]
    bunch = make_bunch(lat)
    seen = []

    def hook(
        b: pybmad.BunchStruct,
        ele: pybmad.EleStruct,
        err: bool,
        centroid: pybmad.CoordStructArray1D | None,
        direction: int | None,
        finished: bool,
        bunch_track: pybmad.BunchTrackStruct | None,
    ) -> tuple[bool, bool]:
        assert isinstance(b, pybmad.BunchStruct)
        assert isinstance(ele, pybmad.EleStruct)
        assert isinstance(err, bool)
        assert centroid is None or isinstance(centroid, pybmad.CoordStructArray1D)
        assert direction is None or isinstance(direction, int)
        assert isinstance(finished, bool)
        assert bunch_track is None or isinstance(bunch_track, pybmad.BunchTrackStruct)
        logger.info(f"\nHook: {b=} {ele=} {err=} {centroid=} {direction=} {finished=} {bunch_track}")
        seen.append((ele.name, centroid, direction, bunch_track, len(b.particle)))
        return (False, True)  # err=False, finished=True

    bmad.hooks.track1_bunch = hook
    pybmad.track1_bunch(bunch, branch.ele[1])

    assert len(seen) == 1
    name, centroid, _direction, bunch_track, n_particle = seen[0]
    assert name == branch.ele[1].name
    assert centroid is None
    assert bunch_track is None  # optional arguments absent
    assert n_particle == 1


def test_installed_hook_survives_interpreter_shutdown():
    """Regression: a hook left installed at exit must not crash the process during
    interpreter finalization.

    The Python callable is captured by an owning ``nb::object`` in a C++ file-static
    ``std::function``; if not released before ``Py_Finalize`` it segfaults at exit.
    Installing a hook is enough to arm this -- no tracking is needed.
    """
    code = (
        "import pybmad\n"
        "from pybmad import bmad, tao\n"
        "bmad.hooks.track1_postprocess = lambda *a: None\n"
        "tao.hooks.lattice_calc = lambda ok: None\n"
    )
    pybmad_parent = str(pathlib.Path(pybmad.__file__).resolve().parents[1])
    proc = subprocess.run(
        [sys.executable, "-c", code],
        env={**os.environ, "PYTHONPATH": pybmad_parent},
        capture_output=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr.decode()
