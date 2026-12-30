"""Cytosolic glyoxalase cycle using HAGH isoform 2, Q16775 RHEA:21864.

PMID 8550579 recombinant human enzyme: Km 187 micromolar for
S-D-lactoylglutathione. The lower 29 micromolar value concerns
mandeloylglutathione. Use a synthetic 1 U midpoint for the former.
The methylglyoxal cohort also feeds KCNAB2. Follow GSH commitment
and recovery explicitly. D-lactate stays separate from LDHA substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_kcnab2 import carbonyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlyoxalaseCycle(Component):
    source = (
        "GLO1 Q04760 acts on the spontaneous hemithioacetal. Assume "
        "reversible condensation and 1 T residence at each upstream "
        "stage for unit inputs. Choose HAGH turnover 2/T to clear "
        "1 U/T at half saturation. Buffer metals, water and protons. "
        "Allow two reference exits per T for each competing pair."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    carbonyl: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    rearrangement = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(carbonyl, capacity=limit * carbonyl, grant=proportional)
    exits = share(adduct, capacity=limit * adduct, grant=proportional)
    bind = cycle(rate=encounter * carbonyl * thiol,
                 per_cycle=[spend(1, carbonyl), spend(1, thiol), form(1, adduct)])
    unbind = cycle(rate=release * adduct,
                   per_cycle=[spend(1, adduct), form(1, carbonyl), form(1, thiol)])
    rearrange = cycle(rate=rearrangement * first * adduct,
                      per_cycle=[spend(1, adduct), form(1, ester)], publish_extent=True)
    recover = cycle(rate=turnover * second * ester / (1 * U + ester),
                    per_cycle=[spend(1, ester), form(1, thiol), form(1, acid)], publish_extent=True)


glo1, hagh, adduct, ester, acid = (
    cell.stock(cytosol, name, U) for name in (
        "active_glo1", "active_hagh_isoform2", "methylglyoxal_hemithioacetal",
        "s_d_lactoylglutathione", "d_lactate",
    )
)
route = GlyoxalaseCycle(first=glo1, second=hagh, carbonyl=carbonyl, thiol=gsh,
                        adduct=adduct, ester=ester, acid=acid)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (glo1, hagh) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced cytosolic metalloenzyme supply."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T lifetime slow relative to GSH cycling."),
    )),
)
start: dict[Stock, Quantity] = {glo1: 1 * U, hagh: 1 * U, adduct: 0 * U, ester: 0 * U, acid: 0 * U}


# Human GLO1, UniProtKB 2026_04 Q04760. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q04760, RHEA:19069, reviewed subunit annotation, PMID 23122816, PMID 9218781,
# PMID 9705294.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
# Only free competent equivalents dissociate. Keep the redox-held population separate.
# Retain the existing allocation for the mature pool.
glo1_assembly, expression_birth = assemble_supply(
    parts, "GLO1", glo1, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=True,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.05 / T,
    source="GLO1 precursor loss is illustrative. UniProtKB Q04760 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=hagh).named("bl_l03_hagh_hagh_access"),
)
