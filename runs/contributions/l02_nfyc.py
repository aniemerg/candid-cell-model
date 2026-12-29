"""Q13952. Can NF-YC limit productive import while NF-YA still arrives?

PMID 15964792 distinguishes KPNB1 delivery of A and IPO13 delivery
of the B:C histone-fold dimer. Select that route with a nuclear
1:1:1 product (PMID 23332751). No promoter specificity or output
assumed. Only KPNB1 recycles over this pulse. Retain one nuclear
Ran-GTP with each spent IPO13 as in the IPO11 comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l06_rpl4 import target, ran_gtp, complexed
from runs.contributions.l08_ipo11 import DirectImport
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NFYAssembly(ProteoglycanRetention):
    source = "Assume unit association as for direct import and 10 T residence of each assembly."


a, b, c, dimer, ipo13, loaded_a, loaded_bc = cyt = tuple(
    cell.stock(cytosol, name, U) for name in (
        "nfya", "nfyb", "nfyc", "nfyb_nfyc", "ipo13", "kpnb1_nfya", "ipo13_nfyb_nfyc",
    )
)
single, pair, returning, trimer = nuc = tuple(cell.stock(nucleus, name, U) for name in (
    "nfya", "nfyb_nfyc", "ipo13_ran_gtp", "assembled_nfya_nfyb_nfyc",
))
parts: tuple[Component, ...] = (
    Access(pool=c).named("nfyc_access"),
    Access(pool=dimer).named("nfyc_dimer_access"),
    NFYAssembly(core=b, partner=c, bound=dimer, off=0.1 / T).named("nfyc_dimer"),
    DirectImport(receptor=ipo13, cargo=dimer, bound=loaded_bc, ran=ran_gtp,
                 delivered=pair, returning=returning).named("ipo13_nfyc"),
    DirectImport(receptor=target, cargo=a, bound=loaded_a, ran=ran_gtp,
                 delivered=single, returning=complexed).named("kpnb1_nfya"),
    NFYAssembly(core=pair, partner=single, bound=trimer, off=0.1 / T).named("nfy_trimer"),
    # Several promoters and trimer dissociation draw on one nuclear pool. The owner divides it.
    Access(pool=trimer).named("nfy_trimer_access"),
    synthesis(c, 0 * U / T, source="Optional newly translated NF-YC pulse."),
    degradation(c, 0.1 / T, source="Borrow IPO11 cargo 10 T unassembled lifetime."),
)
# Vary C at fixed A, B and IPO13. Compare KPNB1-dependent uL23
# arrival and nuclear trimer. C occurs once in free, dimer, loaded_bc,
# pair and trimer. Both import steps consume shared nuclear Ran-GTP.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*cyt, *nuc)}
