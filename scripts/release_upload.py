#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Replace files on a rolling GitHub release without a window in which a file
is missing if an upload fails.

`gh release upload --clobber` deletes the existing asset first and then
uploads; if the upload fails, the old file is gone and the catalog points at
a missing download until the next good run. Instead, per file:

  1. upload it as NAME.uploading (the live NAME is untouched meanwhile);
  2. rename the live NAME to NAME.replaced, then NAME.uploading to NAME
     (two quick metadata calls; if either fails, NAME.replaced is renamed
     back);
  3. delete NAME.replaced.

GitHub sometimes answers a rename or delete with an error although it was
carried out. So after an error the asset itself is looked up: if the change is
there the run goes on, otherwise the call is repeated a few times.

Leftovers from an interrupted run are cleaned up first, release-wide (also
for files not regenerated this run): a NAME.replaced with no NAME is
restored to NAME, other leftovers are deleted.

Each file is handled on its own: a failure is reported and the next file is
still tried; the exit code is 1 if any file failed. The release is created
(without files, --latest=false) if it does not exist.

Usage (needs the gh CLI, authenticated; GH_TOKEN in workflows):
    python3 release_upload.py TAG FILE... --repo owner/name --title TITLE
        [--notes-file FILE | --notes TEXT]

Stdlib only.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

TMP_SUFFIX = ".uploading"
OLD_SUFFIX = ".replaced"
RETRY_DELAYS = (2, 5)  # seconds before the 2nd and 3rd try of a rename or delete


class GhError(RuntimeError):
    pass


def gh(*args) -> bytes:
    r = subprocess.run(["gh", *args], capture_output=True)
    if r.returncode != 0:
        raise GhError(f"gh {' '.join(args[:3])}: {r.stderr.decode(errors='replace').strip()}")
    return r.stdout


def get_release(tag: str, repo: str):
    try:
        return json.loads(gh("api", f"repos/{repo}/releases/tags/{tag}"))
    except GhError as e:
        if "Not Found" in str(e) or "404" in str(e):
            return None
        raise


def list_assets(release_id: int, repo: str) -> dict:
    """{name: asset id} of every asset of the release."""
    out = gh("api", "--paginate", f"repos/{repo}/releases/{release_id}/assets?per_page=100",
             "--jq", ".[] | [.name, .id] | @tsv")
    assets = {}
    for line in out.decode().splitlines():
        if line.strip():
            name, aid = line.rsplit("\t", 1)
            assets[name] = int(aid)
    return assets


def asset_name(asset_id: int, repo: str):
    """Current name of an asset, None if it does not exist."""
    try:
        return json.loads(gh("api", f"repos/{repo}/releases/assets/{asset_id}"))["name"]
    except GhError as e:
        if "HTTP 404" in str(e):
            return None
        raise
    except (ValueError, KeyError, TypeError) as e:
        raise GhError(f"unreadable answer for asset {asset_id}: {e}") from e


def change_asset(what: str, asset_id: int, wanted, repo: str, *args) -> None:
    """Run a gh call that should leave the asset named `wanted` (None:
    deleted). After an error, check whether it was carried out anyway; if not,
    try again. Raises the last error if the change never shows."""
    for delay in (*RETRY_DELAYS, None):
        try:
            gh(*args)
            return
        except GhError as e:
            error = e
        print(f"  {what}: {error}", file=sys.stderr)
        try:
            current = asset_name(asset_id, repo)
        except GhError as e:
            print(f"  could not check asset {asset_id}: {e}", file=sys.stderr)
        else:
            if current == wanted:
                print("  the change was made despite the error; going on", file=sys.stderr)
                return
            if current is None:
                break  # the asset is gone: no use trying again
        if delay is not None:
            time.sleep(delay)
    raise error


def rename_asset(asset_id: int, new_name: str, repo: str) -> None:
    change_asset(f"rename to {new_name}", asset_id, new_name, repo,
                 "api", "-X", "PATCH", f"repos/{repo}/releases/assets/{asset_id}",
                 "-f", f"name={new_name}")


def delete_asset(asset_id: int, repo: str) -> None:
    change_asset(f"delete asset {asset_id}", asset_id, None, repo,
                 "api", "-X", "DELETE", f"repos/{repo}/releases/assets/{asset_id}")


def clean_leftovers(name: str, assets: dict, release_id: int, repo: str) -> dict:
    tmp, old = name + TMP_SUFFIX, name + OLD_SUFFIX
    if old in assets and name not in assets:
        print(f"  restoring {old} -> {name} (left by an interrupted run)", file=sys.stderr)
        rename_asset(assets[old], name, repo)
    else:
        if old in assets:
            delete_asset(assets[old], repo)
    if tmp in assets:
        delete_asset(assets[tmp], repo)
    return list_assets(release_id, repo)


def recover_release(release_id: int, repo: str) -> list:
    """Release-wide cleanup of an interrupted run, done before any upload so
    it also happens for files that are not regenerated this time: restore
    every NAME.replaced whose NAME is missing, delete the other leftovers.
    Each asset is handled on its own; returns the names that failed."""
    failed = []
    assets = list_assets(release_id, repo)
    for leftover, aid in sorted(assets.items()):
        try:
            if leftover.endswith(OLD_SUFFIX):
                name = leftover[:-len(OLD_SUFFIX)]
                if name not in assets:
                    print(f"  restoring {leftover} -> {name} (left by an interrupted run)",
                          file=sys.stderr)
                    rename_asset(aid, name, repo)
                else:
                    delete_asset(aid, repo)
            elif leftover.endswith(TMP_SUFFIX):
                delete_asset(aid, repo)
        except GhError as e:
            print(f"  could not clean up {leftover}: {e}", file=sys.stderr)
            failed.append(leftover)
    return failed


def replace_file(tag: str, path: str, release_id: int, repo: str, workdir: str) -> None:
    name = os.path.basename(path)
    tmp, old = name + TMP_SUFFIX, name + OLD_SUFFIX
    assets = clean_leftovers(name, list_assets(release_id, repo), release_id, repo)

    staged = os.path.join(workdir, tmp)
    shutil.copyfile(path, staged)
    try:
        gh("release", "upload", tag, staged, "--repo", repo)
    finally:
        os.remove(staged)
    assets = list_assets(release_id, repo)
    if tmp not in assets:
        raise GhError(f"{tmp} not found on the release after upload")

    if name in assets:
        try:
            rename_asset(assets[name], old, repo)
            rename_asset(assets[tmp], name, repo)
        except GhError:
            # Put the old file back, also when its own rename failed: that
            # may have been carried out unseen. Nothing is deleted here, as
            # the new file may be the live one; the next run cleans up.
            try:
                rename_asset(assets[name], name, repo)
            except GhError as e:
                print(f"  could not put the old {name} back: {e}", file=sys.stderr)
            raise
        try:
            delete_asset(assets[name], repo)
        except GhError as e:
            # The new file is live; the next run deletes the leftover.
            print(f"  warning: could not delete {old}: {e}", file=sys.stderr)
    else:
        rename_asset(assets[tmp], name, repo)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("tag")
    ap.add_argument("files", nargs="*")
    ap.add_argument("--repo", required=True)
    ap.add_argument("--title", required=True, help="Title if the release has to be created")
    notes = ap.add_mutually_exclusive_group()
    notes.add_argument("--notes-file")
    notes.add_argument("--notes", default="")
    args = ap.parse_args()

    files = [f for f in args.files if os.path.isfile(f)]
    release = get_release(args.tag, args.repo)
    failed = recover_release(release["id"], args.repo) if release else []
    if not files:
        print("No files to upload.", file=sys.stderr)
        sys.exit(1 if failed else 0)

    if release is None:
        print(f"Release {args.tag} does not exist — creating...", file=sys.stderr)
        cmd = ["release", "create", args.tag, "--repo", args.repo, "--title", args.title,
               "--latest=false"]
        cmd += ["--notes-file", args.notes_file] if args.notes_file else ["--notes", args.notes]
        gh(*cmd)
        release = get_release(args.tag, args.repo)
        if release is None:
            sys.exit(f"Release {args.tag} still not found after creating it")

    with tempfile.TemporaryDirectory() as workdir:
        for path in files:
            name = os.path.basename(path)
            print(f"Uploading {name}...", file=sys.stderr)
            try:
                replace_file(args.tag, path, release["id"], args.repo, workdir)
            except (GhError, OSError) as e:
                print(f"  Upload FAILED for {name}: {e}", file=sys.stderr)
                failed.append(name)
    if failed:
        print(f"{len(failed)} file(s) failed: {', '.join(failed)}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
