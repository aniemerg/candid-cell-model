"""A transient EGFR docking site connects ligand input to RAF1 and MEK2.

OPM-P01133-P36507, PMID 17081983 is an EGF stimulation survey.
PMID 8910327 supports the Y1068-GRB2-SOS1 route. Use one effective
Y1068 site per EGF:EGFR dimer, temporarily excluding the Y1045 route.
Assume rapid adaptor encounter and membrane retention of delivered
SOS1. Return unmarked dimer after effective site reset with phosphate
release. The existing GEF pool owns RAS nucleotide exchange and loss.

Select HRAS-GTP as the permissive recruitment factor for S338P RAF1
to phosphorylate a separate MEK2 (Reactome R-HSA-5673001). Compare
MEK2 and nuclear ERK2 at fixed inactive MEK2, competent RAF1 and
HRAS-GDP with and without soluble SOS1. Count docked receptor as
two ligands plus two chains, one ATP per occupied dimer and two
per activated MEK2. No new kinase supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import on, gef, phosphate_c
from runs.contributions.l07_ksr1_mek2 import free, mek2
from runs.contributions.l09_egf import pair
from runs.contributions.l12_pak5 import active, reaction, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandRelay(Component):
    source = (
        "Assume one pooled GRB2-SOS1 cargo captured at 1/T at unit ATP "
        "and cargo. Use 1 T effective reset with phosphatase implicit. "
        "Borrow 1 U HRAS midpoint from FGF19 relay and RAF1 MEK1 rate."
    )
    receptor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ras: Stock = reads_amount(U)
    raf: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=k * receptor * soluble * atp,
                    per_cycle=[move(1, receptor, occupied), spend(1, soluble), move(1, atp, adp)])
    release = cycle(rate=reset * occupied, per_cycle=[
        move(1, occupied, receptor), form(1, delivered), form(1, pi),
    ])
    activate = cycle(rate=reaction.transfer * raf * ras / (1 * U + ras) * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


soluble = cell.stock(cytosol, "egfr_recruitable_grb2_sos1", U)
docked = cell.stock(cytosol, "egfr_dimer_py1068_grb2_sos1", U)
parts: tuple[Component, ...] = (
    LigandRelay(receptor=pair, soluble=soluble, occupied=docked, delivered=gef,
                ras=on, raf=active, substrate=free, product=mek2, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {soluble: 0 * U, docked: 0 * U}
