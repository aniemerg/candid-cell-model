"""P46597 RHEA:15573. Reactome R-HSA-209792 for serotonin
acetylation. PMID 22775292 for human ASMT structure. Count competent
sites on assembled dimers. Conditional pineal pulse without clock
regulation. Assume rapid nucleocytosolic SAM and SAH exchange,
buffered pH and one transfer per T at unit inputs. Compare MAOA
oxidation at fixed DDC input and methyl donor availability for KMT2A
as ASMT drains N-acetylserotonin. Retain one acetyl and one methyl
group per melatonin, with exchange handled by l05_mt1."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l10_maoa import serotonin
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access


class PinealTransfers(Component):
    source = __doc__
    aanat: Stock = reads_amount(U)
    asmt: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    melatonin: Stock = reads_amount(U)
    serotonin: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    acetylation = parameter(1 / (U * U * T), nonnegative=True)
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(serotonin, capacity=ceiling * serotonin, grant=proportional)
    acetylate = cycle(
        rate=acetylation * aanat * serotonin * acetyl,
        per_cycle=[move(1, serotonin, intermediate), move(1, acetyl, coa)], publish_extent=True)
    methylate = cycle(
        rate=methylation * asmt * intermediate * sam,
        per_cycle=[move(1, intermediate, melatonin), move(1, sam, sah)], publish_extent=True)


aanat = cell.stock(cytosol, "active_aanat", U)
asmt = cell.stock(cytosol, "active_asmt_sites", U)
intermediate = cell.stock(cytosol, "n_acetylserotonin", U)
melatonin = cell.stock(cytosol, "melatonin", U)
reaction = PinealTransfers(
    aanat=aanat,
    asmt=asmt,
    intermediate=intermediate,
    melatonin=melatonin,
    serotonin=serotonin,
    acetyl=donor,
    coa=coa,
    sam=sam,
    sah=sah,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (aanat, asmt,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
), Access(pool=intermediate).named("n_acetylserotonin_access"))  # ASMT and l10_spr_nas both draw on it.
start: dict[Stock, Quantity] = {
    aanat: 0 * U,
    asmt: 0 * U,
    intermediate: 0 * U,
    melatonin: 0 * U,
}
