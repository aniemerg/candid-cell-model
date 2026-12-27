"""Connect a particular polymerase to its own product while the product is being made."""

from dataclasses import dataclass

from cellmodel import Known, Nothing, distinct, nothing


@dataclass(frozen=True)
class Locus:
    name: str
    chromosome_copy: str  # a copy on a particular chromosome


@dataclass(frozen=True)
class Job:
    """One polymerase working on one locus. A returning polymerase gets a new job."""

    name: str
    polymerase: str
    locus: Locus


@dataclass(frozen=True)
class RNA:
    name: str
    origin: Job  # may outlive the job and the chromosome copy
    stage: str  # current processing state


@dataclass(frozen=True)
class Contact:
    factor: str  # one copy of the factor
    partner: str  # the polymerase or RNA it touches


@dataclass(frozen=True)
class Snapshot:
    """What exists at one instant. The contact list is complete."""

    running: tuple[Job, ...]
    products: tuple[RNA, ...]
    contacts: tuple[Contact, ...]

    def current_product(self, polymerase: str) -> RNA | Nothing:
        """The product of this polymerase's running job. The relation ends when the job ends."""
        for rna in self.products:
            if rna.origin in self.running and rna.origin.polymerase == polymerase:
                return rna
        return nothing

    def touches(self, factor: str, partner: str) -> bool:
        return Contact(factor, partner) in self.contacts


def qualifying_polymerases(now: Snapshot) -> Known[int]:
    """Count distinct p with a common s contacting p and current_product(p)."""
    pairs: list[tuple[str, str]] = []
    for job in now.running:
        product = now.current_product(job.polymerase)
        if isinstance(product, Nothing):
            continue
        for factor in {c.factor for c in now.contacts}:
            if now.touches(factor, job.polymerase) and now.touches(factor, product.name):
                pairs.append((job.polymerase, factor))
    return distinct(pairs, by=lambda pair: pair[0])


def factors_with_two_contacts(now: Snapshot) -> Known[int]:
    """The count that cannot tell the two pairings apart."""
    factors = {c.factor for c in now.contacts}
    return distinct(
        [f for f in factors if sum(1 for c in now.contacts if c.factor == f) == 2], by=str
    )
