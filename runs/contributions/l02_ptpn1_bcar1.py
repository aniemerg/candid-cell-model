"""OPR-P18031-P56945. PTP1B must dock on the p130Cas SH3 domain
before it dephosphorylates it, so Cas-CRK complexes fall.

PMID 9418872 (Liu et al. 1998, Mol Cell Biol, with the 1996 J Biol
Chem work it reports): PTP1B associates with p130Cas through a
proline-rich sequence on PTP1B and the SH3 domain of p130Cas;
wild-type PTP1B causes substantial tyrosine dephosphorylation of
p130Cas, while a catalytically competent proline-to-alanine mutant
that cannot bind Cas does not; and PTP1B lowers p130Cas-Crk complex
formation. That is the step behind the signed edge, and the docking
requirement is what distinguishes it from the dilute-substrate
dephosphorylation l10_ptpn12 already gives PTPN12.

Coded here: active PTP1B binds mobile phospho-BCAR1 of l02_cas
reversibly, and only the bound state removes the one exposed
phosphotyrosine that controls CRK docking, returning the enzyme and
leaving the mobile dephospho-BCAR1 of l10_ptpn12. So the two
phosphatases compete for the same phospho pool with different
mechanisms, and the adhesion complex of l02_cas, which holds one CRK
set, forms less often; the dephospho pool is what l01_fak_cas
re-docks on active FAK/Src.

What is assumed: the 1/(U T) encounter and 2 T residence this cell
uses for SH3 contacts, a 1 T turnover once bound, and that assembled
and docked Cas are spared, as l10_ptpn12 assumes. The work is in rat
3Y1 fibroblasts with transformation as its readout; neither
transformation nor MAP kinase activation is a stock here and neither
is claimed. The enzyme is the ER-anchored PTP1B pool l11_ptpn1 already owns,
with its supply and loss, so the insulin receptor reset there and this
Cas reset compete for one phosphatase; that pool gained a second
consumer here, so its one policy is added in its owner's file. PTP1B
sits in the ER membrane with its catalytic face in the cytosol, which
this cell indexes under cytosol as it does other membrane-facing
pools, and no restriction to ER-proximal substrate is modelled, which
is a simplification. Hepatocyte PTPN1 1.04e5 copies per cell and
half-lives 48.563 and 48.445 h (PMIDs 35579278 and 29449567) are
whole-cell values, not mapped to U or T.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_cas import cas
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ptpn12 import bare
from runs.contributions.l11_ptpn1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DockedDephosphorylation(Component):
    source = (
        "PMID 9418872 proline-rich to SH3 docking and the inactive "
        "non-binding mutant. Assume one PTP1B per Cas, 1/(U T) "
        "encounter and 2 T residence as for other SH3 contacts, and "
        "1 T turnover once docked. Water buffered. No rate measured."
    )
    enzyme: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=association * enzyme * mobile,
                 per_cycle=[move(1, mobile, docked), spend(1, enzyme)])
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, mobile), form(1, enzyme)])
    reset = cycle(rate=turnover * docked,
                  per_cycle=[spend(1, docked), form(1, bare), form(1, enzyme), form(1, pi)],
                  publish_extent=True)


docked = cell.stock(cytosol, "ptpn1_sh3_phospho_bcar1", U)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("l02_ptpn1_bcar1_access"),
    DockedDephosphorylation(enzyme=active, mobile=cas, docked=docked, bare=bare,
                            pi=phosphate_c).named("l02_ptpn1_bcar1_reset"),
)
# The docked state counts one PTP1B and one phospho-BCAR1 with its
# phosphate. Vary PTP1B at matched PTPN12 and compare the adhesion
# complex of l02_cas with the dephospho pool.
start: dict[Stock, Quantity] = {docked: 0 * U}
