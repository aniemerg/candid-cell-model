"""Q8N653. Dharmaiah et al. structural series including PDB
9MF1 and human RIT1 turnover doi:10.1126/science.aav1444.
Use the GDP products of existing RIT1 and MRAS hydrolysis.
Assume access to the same endomembrane pool. Model MRAS binding
only as a competitor during the RIT1 pulse. GTP-bound forms
remain outside. Track GDP on occupied clients until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_rit1 import off
from runs.contributions.l06_mras_hydrolysis import resting
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RasCapture(InhibitorBinding):
    source = (
        "Frederick National Laboratory summary of Dharmaiah et al. "
        "gives GDP-state Kd around 4–5 micromolar for both. Use "
        "matched binding at 1/(U T) and 0.5/T without concentration "
        "calibration. Assume one client per paired ligase set."
    )


class RitTransfer(Component):
    source = (
        "Borrow 1 T unit donor transfer from PER1. Assume one "
        "charged package and effective release from membrane "
        "with nucleotide dissociation upon tagging."
    )
    held: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * held * package, per_cycle=[
        move(1, held, tagged), spend(1, package), form(1, ligase), form(1, nucleotide),
    ], publish_extent=True)


receptor, ligase, rit, other, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "paired_lztr1", "crl3_lztr1", "crl3_lztr1_rit1_gdp", "crl3_lztr1_mras_gdp",
        "tagged_rit1", "proteasome_rit1", "retired_rit1",
    )
)
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=receptor, active=ligase).named("assemble_lztr1"),
    RasCapture(inhibitor=ligase, partner=off, bound=rit).named("lztr1_rit1"),
    RasCapture(inhibitor=ligase, partner=resting, bound=other).named("lztr1_mras"),
    RitTransfer(held=rit, ligase=ligase, package=donor, tagged=tagged, nucleotide=gdp),
    Access(pool=ligase).named("lztr1_access"),
    Access(pool=rit).named("lztr1_rit_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_rit1"),
    Process(bound=busy, free=free, products=retired).named("process_rit1"),
    synthesis(receptor, 0 * U / T, source="Optional paired endomembrane adaptor."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T idle lifetime from KEAP1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
