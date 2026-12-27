"""A job that follows its carrier, so that it finishes in whichever cell holds the carrier."""

from collections.abc import Mapping
from dataclasses import dataclass, replace

from cellmodel import Inapplicable, Quantity


@dataclass(frozen=True)
class Holdings:
    """What one cell holds. Pieces are whole. The tracer is divisible."""

    volume: Quantity
    tracer: Quantity
    free: int
    held: int = 0
    finished: int = 0
    carriers: frozenset[str] = frozenset()

    @property
    def concentration(self) -> Quantity:
        """Derived from local holdings."""
        return self.tracer / self.volume

    @property
    def pieces(self) -> int:
        return self.free + self.held + self.finished


@dataclass(frozen=True)
class Job:
    name: str
    subject: str  # the carrier this job follows
    held: int  # pieces claimed into held(subject, job)
    due: Quantity  # exactly once for this job
    # deliver: to the current owner of the subject upon completion


@dataclass(frozen=True)
class World:
    cells: Mapping[str, Holdings]
    jobs: tuple[Job, ...] = ()
    ended: tuple[str, ...] = ()  # cells that no longer exist

    def owner_of(self, carrier: str) -> str | Inapplicable:
        """The cell that holds a carrier now."""
        for name, cell in self.cells.items():
            if carrier in cell.carriers:
                return name
        return Inapplicable(f"No cell holds {carrier}.")

    def holdings(self, cell: str) -> Holdings | Inapplicable:
        """A cell's holdings. A cell that divided is absent, which differs from holding nothing."""
        if cell in self.ended:
            return Inapplicable(f"{cell} no longer exists. It divided.")
        return self.cells[cell]


def start_job(world: World, name: str, *, carrier: str, due: Quantity) -> World:
    """Claim: take one free piece into held(carrier, job)."""
    owner = world.owner_of(carrier)
    if isinstance(owner, Inapplicable):
        raise ValueError(owner.reason)
    cell = world.cells[owner]
    if cell.free < 1:
        raise ValueError(f"{owner} has no free piece to claim.")
    claimed = replace(cell, free=cell.free - 1, held=cell.held + 1)
    job = Job(name, subject=carrier, held=1, due=due)
    return replace(world, cells={**world.cells, owner: claimed}, jobs=(*world.jobs, job))


def divide(world: World, parent: str, *, into: Mapping[str, Holdings]) -> World:
    """Replace a parent by its daughters. The supplied split must account for everything once."""
    before = world.cells[parent]
    after = list(into.values())
    if sum((d.volume for d in after), 0 * before.volume) != before.volume:
        raise ValueError("The daughters' volumes do not sum to the parent's.")
    if sum((d.tracer for d in after), 0 * before.tracer) != before.tracer:
        raise ValueError("The daughters' tracer does not sum to the parent's.")
    if sum(d.pieces for d in after) != before.pieces:
        raise ValueError("The daughters' pieces do not sum to the parent's.")
    carriers = [c for d in after for c in d.carriers]
    if sorted(carriers) != sorted(before.carriers):
        raise ValueError("Each carrier needs exactly one destination.")
    for name, daughter in into.items():
        owed = sum(job.held for job in world.jobs if job.subject in daughter.carriers)
        if daughter.held != owed:
            raise ValueError(f"A held piece follows its carrier. {name} should hold {owed}.")
    cells = {name: cell for name, cell in world.cells.items() if name != parent}
    return replace(world, cells={**cells, **into}, ended=(*world.ended, parent))


def complete(world: World, name: str) -> World:
    """Deliver to the current owner of the job's subject, then retire the job."""
    job = next(j for j in world.jobs if j.name == name)
    owner = world.owner_of(job.subject)
    if isinstance(owner, Inapplicable):
        raise ValueError(owner.reason)
    cell = world.cells[owner]
    delivered = replace(cell, held=cell.held - job.held, finished=cell.finished + job.held)
    remaining = tuple(j for j in world.jobs if j.name != name)
    return replace(world, cells={**world.cells, owner: delivered}, jobs=remaining)
