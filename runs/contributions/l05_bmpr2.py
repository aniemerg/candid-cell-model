"""Q13873. PMID 19366699 supports BMPRII contribution to BMP9-
ALK1 signaling in human pulmonary artery endothelial cells. Select
SMAD1. Transfer the ActRIIB 2:2 receptor stoichiometry to BMPRII
as an assumption. Count pairs of accessible type II chains separately
from those preallocated to BMPR1B. The pair unit implies co-availability,
without requiring stable dimerization in isolation.

Vary BMPRII delivery and compare ActRIIB capture and SMAD1 activation
after matched BMP9. One BMP9 dimer, two ALK1 and two BMPRII remain
together until retirement. Each priming consumes two ATP in total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_eng import accessible
from runs.contributions.l08_acvrl1 import EndothelialAlk1, adp_c, atp_c, smad1, smad1_p
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BmprCapture(Component):
    source = "Borrow ActRIIB encounter scale after ENG release. Ignore mixed type II pairs."
    substrate: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * substrate * pair,
                    per_cycle=[move(1, substrate, assembled), spend(1, pair)], publish_extent=True)


class BmprTransfer(EndothelialAlk1):
    source = "PMID 19366699. Assume constitutively competent BMPRII, ActRIIB priming kinetics and dual SMAD1 transfer."


pair, poised, active = (
    cell.stock(cytosol, name, U) for name in (
        "surface_bmpr2_pairs", "surface_bmp9_bmpr2_alk1", "surface_bmp9_bmpr2_alk1_p",
    )
)
parts: tuple[Component, ...] = (
    BmprCapture(substrate=accessible, pair=pair, assembled=poised),
    BmprTransfer(poised=poised, active=active, substrate=smad1, product=smad1_p, donor=atp_c, spent=adp_c),
    Access(pool=pair).named("bmpr2_pair_access"),
    Access(pool=poised).named("bmpr2_alk1_activation_access"),
    synthesis(pair, 0 * U / T, source="Optional endothelial BMPRII delivery in pair equivalents."),
    *(degradation(s, 0.1 / T, source="Borrow ActRIIB complex 10 T residence.") for s in (pair, poised, active)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, poised, active)}
