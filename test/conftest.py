from __future__ import annotations

import pytest

from tools.run_test_bundle import PRIMARY_BUNDLES, _resolve_bundle


RELEASE_SELECTORS = _resolve_bundle("release")


def _matches(nodeid: str, selectors: tuple[str, ...]) -> bool:
    # Pytest node IDs are relative to the project root on all platforms.
    # Bundles may select directories, files, or individual test functions.
    return any(
        nodeid == selector
        or nodeid.startswith((selector + "/", selector + "::", selector + "["))
        for selector in selectors
    )


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    for item in items:
        markers = {
            name for name, selectors in PRIMARY_BUNDLES.items()
            if _matches(item.nodeid, selectors)
        }
        if _matches(item.nodeid, RELEASE_SELECTORS):
            markers.add("release_gate")
        if item.nodeid.startswith("test/core_numerics/"):
            markers.add("core_numerics")
        if "supplemental_numerics" in markers:
            markers.remove("supplemental_numerics")
            markers.add("numerics")
        if markers and "smoke" not in markers:
            markers.add("requires_opencl")
        for name in sorted(markers):
            item.add_marker(getattr(pytest.mark, name))
