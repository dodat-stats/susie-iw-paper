"""Process-local cleanup correction for Hail 0.2.135's checkpoint persistence.

The released Backend.persist uses TemporaryFilename for a directory checkpoint.
Its unpersist then calls non-recursive remove. Use TemporaryDirectory instead;
the checkpoint computation and persisted dataset remain exactly the same.
"""
import functools
import hashlib
import inspect
from pathlib import Path
import sys

PATCH_ID = "hail_0_2_135_persist_directory_v1"


def _persist_directory(backend, dataset, temporary_directory):
    manager = temporary_directory(prefix=f"persist_{type(dataset).__name__}", ensure_exists=False)
    path = manager.__enter__()
    try:
        persisted = dataset.checkpoint(path)
    except BaseException:
        # A partial checkpoint can exist even when writing fails. Preserve the write error.
        details = sys.exc_info()
        try:
            manager.__exit__(*details)
        except Exception as cleanup_error:
            print("Hail partial-checkpoint cleanup also failed:", cleanup_error,
                  file=sys.stderr, flush=True)
        raise
    backend._persisted_locations[persisted] = (manager, dataset)
    return persisted


def install():
    """Patch only the known 0.2.135 implementation, before creating a Hail context."""
    import hail as hl
    if hl.__version__.split("-", 1)[0] != "0.2.135":
        return None
    from hail.backend.backend import Backend
    from hail.context import TemporaryDirectory
    if hasattr(Backend.persist, "_aou_cleanup_patch"):
        return Backend.persist._aou_cleanup_patch
    original = Backend.persist
    source = inspect.getsource(original)
    if (original.__module__ != "hail.backend.backend"
            or list(inspect.signature(original).parameters) != ["self", "dataset"]
            or not all(token in source for token in
                       ("TemporaryFilename", "dataset.checkpoint", "_persisted_locations"))):
        raise RuntimeError("Hail 0.2.135 persistence differs from the verified implementation")
    info = dict(patch=PATCH_ID, hail_version=hl.__version__,
                module_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                original_persist_sha256=hashlib.sha256(source.encode()).hexdigest(),
                change="TemporaryDirectory(ensure_exists=False) replaces TemporaryFilename; recursive cleanup")

    @functools.wraps(original)
    def persist(self, dataset):
        return _persist_directory(self, dataset, TemporaryDirectory)

    persist._aou_cleanup_patch = info
    Backend.persist = persist
    print("Applied Hail 0.2.135 temporary-directory cleanup fix; patch SHA256:",
          info["module_sha256"], flush=True)
    return info
