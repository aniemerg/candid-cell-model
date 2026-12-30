"""Apply a measured protein lifetime to an existing birth and retirement pair.

Single exponentials approximate decay while the protein is accessible.
For age-dependent loss, a new chain A can either retire or join the
competent pool B. The early state is kinetic. Identifying it with time
before availability is a hypothesis. In both cases a separate bound or
modified pool may protect protein from the free-pool loss. Consequently a
bulk measurement supplies an alternative rate, not a prediction of the
total cellular half-life. No cell division or fragment recovery is inferred.

The unregulated supply is scaled to keep its isolated competent steady
amount fixed. In the two-state model B = S * kAB / ((kA + kAB) * kB).
Retain zero sources and existing starts. The young cohort starts empty.
A measured message input and any bottlenecks in translation, assembly or
transport still determine delivery. No rescaling of those measurements.

For a fresh cell construction, include genes in USE_REFERENCE to enable
transfers flagged as uncertain. Include genes in USE_ORIGINAL to choose
the original estimates even for default transfers. Both controls affect
the birth and loss together and must be set before importing contributions.
"""

from dataclasses import dataclass
from math import log

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.protein_lifetime_data import PROFILES
from runs.protein_turnover import Degradation, Synthesis, degradation, synthesis


USE_REFERENCE: frozenset[str] = frozenset()
USE_ORIGINAL: frozenset[str] = frozenset()


class Stabilization(Component):
    source = (
        "McShane et al., PMID 27720452, human RPE-1 Supplementary Table 4. "
        "Assume newly delivered chains must survive an early state before use."
    )
    new: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    survive = flow(source=new, target=ready, rate=transfer * new, publish_total=True)


@dataclass(frozen=True)
class Lifetime:
    ready: Stock
    arrival: Stock
    loss: Quantity | None
    survival: Quantity | None
    evidence: str
    acquisition: tuple[Component, ...]

    @property
    def start(self) -> dict[Stock, Quantity]:
        return {} if self.arrival is self.ready else {self.arrival: 0 * U}

    def input(self, prior: Quantity, prior_loss: Quantity) -> Quantity:
        if self.loss is None or not prior.value:
            return prior
        if prior_loss.value <= 0:
            raise ValueError("No finite replacement balance for a positive supply")
        supply = prior * self.loss / prior_loss
        return supply if self.survival is None else supply / self.survival

    def retire(self, prior_loss: Quantity, *, source: str) -> Degradation:
        if self.loss is None:
            return degradation(self.ready, prior_loss, source=source)
        return degradation(self.ready, self.loss, source=self.evidence)

    def renew(self, parts: tuple[Component, ...]) -> tuple[Component, ...]:
        """Replace exactly one pair, before any explicit translation is selected."""
        if self.loss is None:
            return parts
        old, = (p for p in parts if isinstance(p, Synthesis) and p.protein.key == self.ready.key)
        end, = (p for p in parts if isinstance(p, Degradation) and p.protein.key == self.ready.key)
        new = synthesis(self.arrival, self.input(old.rate.value, end.rate.value),
                        source=self.evidence + " Preserve the isolated competent target.")
        loss = self.retire(end.rate.value, source=end.source)
        result = tuple(new if p is old else loss if p is end else p for p in parts)
        return (*result, *self.acquisition)


def lifetime(gene: str, protein: Stock) -> Lifetime:
    """Derive hazards from published hours, using the assumed ten minutes per T."""
    record = PROFILES.get(gene)
    if not record or gene in USE_ORIGINAL or (not record[0] and gene not in USE_REFERENCE):
        return Lifetime(protein, protein, None, None, "", ())
    _, accession, mode, row, data = record
    if mode in ("mid_time", "mid_rate"):
        a, b = data
        per_hour = log(2) / ((a + b) / 2) if mode == "mid_time" else log(2) * (1 / a + 1 / b) / 2
        ref = f"PMID 29449567, nondividing human hepatocytes, Supplementary Data 2 row {row}."
    else:
        ref = f"PMID 27720452, human RPE-1 Supplementary Table 4 row {row}."
        per_hour = data[0] if mode == "one" else data[1]
    source = (f"{gene} {accession}, {ref} Assume 10 min/T. Transfer whole-protein "
              "loss to the accessible cohort, retaining separate bound pools.")
    loss = (per_hour / 6) / T
    if mode != "young":
        return Lifetime(protein, protein, loss, None, source, ())

    from runs.contributions.l09_turnover import Access
    from runs.expression_inventory import cytosol
    from runs.nuclear_inventory import cell, nucleus

    key = str(protein.key)
    compartment, name = key.split(".", 1)
    young = cell.stock({"cytosol": cytosol, "nucleus": nucleus}[compartment],
                       name + "_newly_delivered", U)
    prefix = key.replace(".", "_") + "_age_"
    k_a, _, k_ab = data
    early = (k_a / 6) / T
    transition = (k_ab / 6) / T
    total = early + transition
    stages = (
        degradation(young, early, source=source + " Loss from the early cohort."),
        Stabilization(new=young, ready=protein, transfer=transition).named(prefix + "stabilize"),
        Access(pool=young, ceiling=total).named(prefix + "allocation"),
    )
    return Lifetime(protein, young, loss, transition / total, source, stages)
