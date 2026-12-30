"""O75312, human eEF1A interaction PMID 9852145. Borrow folding
logic from yeast reconstitution PMID 36630955 and Mol Cell 2023
PII S1097276523006019. Assume a permissive co-chaperone and model
only productive release retaining GTP, no abortive GTP hydrolysis.
One completed eEF1A1 chain per conditional input. The new loaded
factor joins l02_eef1a1 and can deliver aminoacyl-tRNA or unload
to the BPOZ2 client pool. No additional mature factor source here.
Assume 1 T capture at unit ZPR1 and 1 T maturation at unit GTP,
using the l02_eef1a1 encounter scale. Bound ZPR1 escapes free loss."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l10_cyclase import gtp


class ElongationFolding(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    unfolded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * active * unfolded,
                    per_cycle=[spend(1, active), spend(1, unfolded), form(1, bound)])
    fold = cycle(rate=maturation * bound * gtp,
                 per_cycle=[spend(1, bound), spend(1, gtp), form(1, active), form(1, loaded)],
                 publish_extent=True)


active = cell.stock(cytosol, "free_zpr1", U)
unfolded = cell.stock(cytosol, "new_unfolded_eef1a1", U)
bound = cell.stock(cytosol, "zpr1_folding_eef1a1", U)
reaction = ElongationFolding(
    active=active,
    unfolded=unfolded,
    bound=bound,
    gtp=gtp,
    loaded=loaded,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    unfolded: 0 * U,
    bound: 0 * U,
}


# P68104, human EEF1A1. HPA hepatocyte RNA ENSG00000156508.
# Tiana et al., RNA 2020, PMID 32295863, Supplementary Table S1,
# EEF1A1 row 2488. Normoxic human endothelial RNA half-lives of
# 14.9905, 33.7538 and 17.9128 hours give a median of 17.9128 h.
# Borrow that time for this finite cohort. PMID 9852145 supports
# interaction with ZPR1. Folding is the existing downstream assumption.
# ZPR1 starts empty here, so released chains wait for independent
# chaperone availability. No GTP-bound or mature factor is created here.
from runs import carrier_supply

expression_birth_eef1a1 = None
if "EEF1A1" in carrier_supply.PULSES:
    expression_birth_eef1a1 = carrier_supply.pulse(
        "EEF1A1", unfolded, residues=462, ncpm=449.2,
        half_hours=17.9127734, endogenous=False,
        rapid_clearance=False,
    )
    parts = (*parts, *expression_birth_eef1a1.parts)
    start.update(expression_birth_eef1a1.start)


from runs import zpr1_exchange

if zpr1_exchange.HYDROLYSIS:
    reaction, parts = zpr1_exchange.replacing(reaction, parts, start)
