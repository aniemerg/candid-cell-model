"""Reactome R-HSA-6782895. Human Q9NV66 EC 4.1.3.44 by similarity:
two pyruvate carbons enter the ring, one exits as CO2. Count a
competent FMN and iron-sulfur holoenzyme. Buffer water and reducing
environment. Borrow TYW2 rapid nucleocytosolic SAM exchange and
assume 1/T conversion at 1 U holoenzyme, 1 U pyruvate and 4 U SAM.
Supply the m1G37 tRNA-Phe cohort separately from finished tRNA."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l04_elp3 import met, deoxy
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l12_tyw2 import early


class WyosineRing(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    close_ring = cycle(
        rate=activity * active * substrate * pyruvate * sam,
        per_cycle=[spend(1, substrate), spend(1, pyruvate), spend(1, sam),
                   form(1, early), form(1, met), form(1, deoxy), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "holo_tyw1", U)
substrate = cell.stock(cytosol, "trna_phe_m1g37", U)
reaction = WyosineRing(
    active=active,
    substrate=substrate,
    met=met,
    deoxy=deoxy,
    sam=sam,
    pyruvate=pyruvate,
    gas=gas,
    early=early,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    substrate: 0 * U,
}


# TYW1 (UniProt Q9NV66, RHEA:36347) supplies the cytosol pool read by WyosineRing.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TYW1", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
