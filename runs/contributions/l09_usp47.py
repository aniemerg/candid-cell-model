"""PMID 21362556 cytoplasmic USP47 stabilizes newly made POLB.
PMC2771081 HeLa fractions and in vitro ubiquitination support
CHIP extension after Mule priming. Start with a finite extra
monoubiquitinated pulse. Preserve existing basal nuclear supply
and loss. Follow single-cytidine gap filling. Count POLB in free
and occupied conjugates, import-ready and nuclear states, tagged,
busy and peptides. Return one ubiquitin on rescue only.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_dnaja2 import ligase, donor
from runs.contributions.l08_usp9x import ReleaseReceptor, ubiquitin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_polb import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolymeraseRescue(ReleaseReceptor):
    source = (
        "Borrow USP9X 2/(U T) capture and 2/T hydrolysis. Assume "
        "one USP47 per substrate and access before CHIP extension. "
        "One shared donor package completes the degradative chain."
    )


class PolymeraseArrival(Component):
    source = "Assume 1 T import after deubiquitination with permissive nuclear transport."
    soluble: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=soluble, target=nuclear, rate=transit * soluble, publish_total=True)


usp, mono, bound, soluble, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_usp47", "monoub_polb", "usp47_monoub_polb", "recovered_polb",
        "chip_tagged_polb", "proteasome_polb", "polb_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    PolymeraseRescue(enzyme=usp, client=mono, bound=bound, receptor=soluble, ub=ubiquitin),
    PolymeraseArrival(soluble=soluble, nuclear=enzyme),
    Access(pool=usp).named("usp47_access"),
    Access(pool=mono).named("monoub_polb_access"),
    synthesis(usp, 0.05 * U / T, source="Assume balanced supply at 1 U like POLB."),
    degradation(usp, 0.05 / T, source="Borrow 20 T free CHIP lifetime."),
    Tagging(ligase=ligase, donor=donor, client=mono, tagged=tagged).named("chip_polb"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_polb"),
    Process(bound=busy, free=free, products=products).named("process_polb"),
)
start: dict[Stock, Quantity] = {
    usp: 1 * U, **{s: 0 * U for s in (mono, bound, soluble, tagged, busy, products)}
}
