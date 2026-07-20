"""Regression tests for the dashboard's molecular-viewer dependency boundary."""

from __future__ import annotations

import builtins
import unittest
from pathlib import Path
from typing import Any

from streamlit.testing.v1 import AppTest


PROJECT_ROOT = Path(__file__).resolve().parents[1]
APP_PATH = PROJECT_ROOT / "app.py"


class DashboardDependencyBoundaryTest(unittest.TestCase):
    def test_dashboard_does_not_import_obsolete_jupyter_viewer_stack(self) -> None:
        """The py3Dmol renderer must work without stmol or ipython_genutils."""
        real_import = builtins.__import__
        blocked_imports: set[str] = set()

        def guarded_import(name: str, *args: Any, **kwargs: Any) -> Any:
            root_module = name.partition(".")[0]
            if root_module in {"stmol", "ipython_genutils"}:
                blocked_imports.add(root_module)
                raise ModuleNotFoundError(f"Blocked obsolete dependency: {root_module}")
            return real_import(name, *args, **kwargs)

        builtins.__import__ = guarded_import
        try:
            app = AppTest.from_file(str(APP_PATH), default_timeout=30).run()
        finally:
            builtins.__import__ = real_import

        self.assertEqual([], list(app.exception))
        self.assertEqual([], list(app.error))
        self.assertEqual(set(), blocked_imports)
        self.assertGreaterEqual(len(app.get("iframe")), 1)


if __name__ == "__main__":
    unittest.main()
