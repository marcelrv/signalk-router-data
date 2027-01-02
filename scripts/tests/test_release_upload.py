# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""release_upload.py against a fake release: errors on calls GitHub did or did
not carry out must never leave a file without its live name."""

import json
import os
import sys

import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import release_upload as U  # noqa: E402

REPO = "o/r"
NAME = "a.grb2"
OLD, TMP = NAME + U.OLD_SUFFIX, NAME + U.TMP_SUFFIX


class FakeGitHub:
    """`faults` maps (method, new name or asset id) to a list with one entry
    per call: "applied" (carried out, but an error comes back), "refused" (not
    carried out) or None (fine). Calls past the end of the list are fine."""

    def __init__(self):
        self.assets = {1: NAME}
        self.faults = {}
        self.lookup_fails = False
        self.calls = []

    def gh(self, *args):
        if args[:2] == ("release", "upload"):
            new = max(self.assets) + 1
            self.assets[new] = os.path.basename(args[3])
            return b""
        if "--paginate" in args:
            return "".join(f"{n}\t{i}\n" for i, n in self.assets.items()).encode()
        if "-X" not in args:
            if self.lookup_fails:
                raise U.GhError("gh api: gh: Bad Gateway (HTTP 502)")
            aid = int(args[1].rsplit("/", 1)[1])
            if aid not in self.assets:
                raise U.GhError("gh api: gh: Not Found (HTTP 404)")
            return json.dumps({"name": self.assets[aid]}).encode()

        method, aid = args[2], int(args[3].rsplit("/", 1)[1])
        new = args[5].split("=", 1)[1] if method == "PATCH" else None
        key = (method, new or aid)
        self.calls.append(key)
        queue = self.faults.get(key, [])
        fault = queue.pop(0) if queue else None
        if fault != "refused":
            if aid not in self.assets:
                raise U.GhError("gh api: gh: Not Found (HTTP 404)")
            if method == "DELETE":
                del self.assets[aid]
            elif any(n == new and i != aid for i, n in self.assets.items()):
                raise U.GhError("gh api -X PATCH: gh: Validation Failed (HTTP 422)")
            else:
                self.assets[aid] = new
        if fault:
            raise U.GhError("gh api -X PATCH: unexpected end of JSON input")
        return b"{}"


@pytest.fixture
def fake(monkeypatch):
    f = FakeGitHub()
    monkeypatch.setattr(U, "gh", f.gh)
    monkeypatch.setattr(U.time, "sleep", lambda s: None)
    return f


def _replace(tmp_path):
    path = tmp_path / NAME
    path.write_bytes(b"new")
    work = tmp_path / "work"
    work.mkdir()
    U.replace_file("tag", str(path), 7, REPO, str(work))


def test_plain_swap(fake, tmp_path):
    _replace(tmp_path)
    assert fake.assets == {2: NAME}


@pytest.mark.parametrize("step", [("PATCH", OLD), ("PATCH", NAME), ("DELETE", 1)])
@pytest.mark.parametrize("fault", ["applied", "refused"])
def test_one_error_on_any_step_still_swaps(fake, tmp_path, step, fault):
    fake.faults[step] = [fault]
    _replace(tmp_path)
    assert fake.assets == {2: NAME}
    assert fake.calls.count(step) == (1 if fault == "applied" else 2)


@pytest.mark.parametrize("step", [OLD, NAME])
def test_lasting_refusal_keeps_the_old_file_live(fake, tmp_path, step):
    fake.faults[("PATCH", step)] = ["refused"] * 3
    with pytest.raises(U.GhError, match="unexpected end of JSON"):
        _replace(tmp_path)
    assert fake.assets == {1: NAME, 2: TMP}
    assert U.recover_release(7, REPO) == []
    assert fake.assets == {1: NAME}


def test_next_run_recovers_when_the_rollback_is_refused_too(fake, tmp_path):
    fake.faults[("PATCH", NAME)] = ["refused"] * 6
    with pytest.raises(U.GhError):
        _replace(tmp_path)
    assert fake.assets == {1: OLD, 2: TMP}
    assert U.recover_release(7, REPO) == []
    assert fake.assets == {1: NAME}


def test_failed_delete_of_the_old_file_is_only_a_warning(fake, tmp_path):
    fake.faults[("DELETE", 1)] = ["refused"] * 3
    _replace(tmp_path)
    assert fake.assets == {1: OLD, 2: NAME}


@pytest.mark.parametrize("step", [OLD, NAME])
def test_applied_but_lookup_down_never_loses_the_live_name(fake, tmp_path, step):
    fake.lookup_fails = True
    fake.faults[("PATCH", step)] = ["applied"] * 3
    with pytest.raises(U.GhError):
        _replace(tmp_path)
    assert NAME in fake.assets.values()


def test_new_file_gone_is_not_retried(fake):
    with pytest.raises(U.GhError, match="404"):
        U.rename_asset(99, NAME, REPO)
    assert len(fake.calls) == 1


def test_recovery_restores_a_file_without_live_name(fake):
    fake.assets = {1: OLD, 2: TMP}
    assert U.recover_release(7, REPO) == []
    assert fake.assets == {1: NAME}
