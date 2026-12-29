"""Q6PCT2. PMID 23512198, mammalian cell and in vitro SCF
experiments support AKT phosphorylation of RAC1 Ser71 before
FBXL19-dependent degradation. Restrict to accessible free GDP-bound
RAC1 and a competent cytosolic AKT1 pulse. Marked receptor remains
GDP-loaded but unavailable for GEF exchange until reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l09_btrc import ScfAssembly, core, donor, PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_kalrn import inactive, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RacDisposal(Component):
    source = (
        "Borrow AKT unit encounter, 2 T reset by excess phosphatase, "
        "l09_btrc SCF capture and standard 0.75/T proteasome service. "
        "Keep S71 phosphate with peptide products and release GDP "
        "upon processing. No change to bound effector cohorts."
    )
    kinase: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    processing = parameter(0.75 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * rac * atp,
                 per_cycle=[move(1, rac, marked), move(1, atp, adp)])
    restore = cycle(rate=reset * marked, per_cycle=[move(1, marked, rac), form(1, phosphate)])
    retire = cycle(rate=processing * busy,
                   per_cycle=[move(1, busy, products), form(1, slots), form(1, gdp)], publish_extent=True)


receptor, ligase, marked, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "free_fbxl19", "active_scf_fbxl19", "rac1_gdp_s71p", "scf_fbxl19_rac1",
        "tagged_rac1_gdp", "proteasome_rac1", "rac1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxl19"),
    RacDisposal(kinase=akt, rac=inactive, marked=marked, atp=atp_c, adp=adp_c,
                phosphate=phosphate_c, busy=busy, slots=free, products=products, gdp=gdp),
    PerRecognition(ligase=ligase, client=marked, bound=held, package=donor, tagged=tagged).named("fbxl19_rac1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_rac1"),
    *(Access(pool=s).named(label) for s, label in ((marked, "rac1_s71_access"),
        (ligase, "fbxl19_access"), (held, "fbxl19_rac1_access"))),
    synthesis(receptor, 0 * U / T, source="Optional soluble FBXL19 supply."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T idle SCF lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, ligase, marked, held, tagged, busy, products)}
