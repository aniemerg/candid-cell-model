"""One module per independently authored set of rules in the shared cell."""

from importlib import import_module
from pathlib import Path
from types import ModuleType


def installed() -> tuple[ModuleType, ...]:
    """Load only the named contribution files in this application package."""
    directory = Path(__file__).parent
    return tuple(
        import_module(f"{__name__}.{path.stem}")
        for path in sorted(directory.glob("*.py"))
        if not path.name.startswith("_")
    )
