"""Shared patch lifecycle for the themed chem-rs packages."""
from importlib import import_module
from threading import RLock


class PatchGroup:
    """Apply and restore a subset of the opt-in upstream patches."""

    def __init__(self, names):
        self._names = tuple(names)
        self._patches = {}
        self._lock = RLock()

    def install(self):
        """Patch available upstream libraries and return the active names.

        A missing upstream is skipped. Other import errors are reported before
        applying patches. A failed installation is unwound in reverse order.
        """
        with self._lock:
            incomplete = [name for name, (_, complete) in self._patches.items() if not complete]
            self._restore(reversed(incomplete))

            pending = {}
            for name in self._names:
                if name in self._patches:
                    continue
                try:
                    pending[name] = import_module(f"chem_rs.{name}")
                except ModuleNotFoundError as exc:
                    if exc.name != name:
                        raise

            attempted = []
            try:
                for name, module in pending.items():
                    self._patches[name] = (module, False)
                    attempted.append(name)
                    module.install()
                    self._patches[name] = (module, True)
            except Exception:
                self._restore(reversed(attempted))
                raise

            return [name for name in self._names if name in self._patches]

    def uninstall(self):
        """Undo patches applied by this group, in reverse installation order."""
        with self._lock:
            self._restore(reversed(tuple(self._patches)))

    def _restore(self, names):
        first_error = None
        for name in names:
            module, _ = self._patches[name]
            self._patches[name] = (module, False)
            try:
                module.uninstall()
            except Exception as exc:
                if first_error is None:
                    first_error = exc
            else:
                del self._patches[name]
        if first_error is not None:
            raise first_error
