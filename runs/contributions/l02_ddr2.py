"""R-HSA-2465890. Binding need not activate a collagen receptor.

PMID 16806867 reports DDR2 binding to both triple-helical and NC1
regions of type X, but phosphorylation with the helix only. Treat
the two orientations as competing encounters on the same accessible
trimer, not as separate ligand supplies. Include common I and II
ligands of DDR1 and DDR2 (PMID 9659900). Resolve one initial
autophosphorylation per preassembled signaling unit. Later Src
cooperation and Shc docking (PMID 11884411) remain outside this pulse.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_col10a1 import mat
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DDR2Access(Component):
    source = "Allow up to four unit ligand demands plus free receptor turnover."
    receptor: Stock = reads_amount(U)
    limit = parameter(5 / T, nonnegative=True)
    access = share(receptor, capacity=limit * receptor, grant=proportional)


class DDR2Priming(Component):
    source = (
        "Borrow DDR1 1 T residence and 0.25/T hazard at unit ATP. "
        "Assume ligand release on commitment and no reset within the "
        "pulse. Retain one phosphate per primed surface unit."
    )
    held: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    access = share(held, capacity=limit * held, grant=proportional)
    prime = cycle(rate=transfer * atp * held,
                  per_cycle=[move(1, held, product), form(1, matrix), move(1, atp, adp)],
                  publish_extent=True)


free = cell.stock(cytosol, "surface_ddr2_competent", U)
primed = cell.stock(cytosol, "surface_ddr2_one_p", U)
nc1 = cell.stock(cytosol, "surface_ddr2_col10_nc1", U)
parts: tuple[Component, ...] = (
    DDR2Access(receptor=free),
    MatrixContact(receptor=free, matrix=mat, bound=nc1,
                  association=0.5 / (U * T), release=1 / T).named("ddr2_nc1_capture"),
    synthesis(free, 0 * U / T, source="Optional mature surface DDR2 only."),
    degradation(free, 0.05 / T, source="Borrow DDR1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, primed: 0 * U, nc1: 0 * U}
# Split type X encounter equally between orientations, preserving
# total nominal encounter rate relative to I and II.
for label, matrix, rate in (("i", collagen, 1), ("ii", fibril, 1), ("x", mat, 0.5)):
    held = cell.stock(cytosol, "surface_ddr2_helix_" + label, U)
    start[held] = 0 * U
    parts += (
        MatrixContact(receptor=free, matrix=matrix, bound=held,
                      association=rate / (U * T), release=1 / T).named("ddr2_bind_" + label),
        DDR2Priming(held=held, matrix=matrix, product=primed,
                    atp=atp_c, adp=adp_c).named("ddr2_prime_" + label),
    )
# At matched type X compare alpha2beta1 adhesion and DDR2 priming
# with varying NC1 access. Both orientations hold receptor and matrix.
# Only helix productive extent contributes to ADP and primed DDR2.
