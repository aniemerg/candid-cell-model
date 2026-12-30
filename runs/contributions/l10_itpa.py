"""Q9BY32 RHEA:29399. A cytosolic ribo-ITP pulse enters IMP salvage.

PMID 11278832 recombinant human enzyme, ITP Km 0.51 mM. Use 5.1 U
at 100 µM/U following l10_nt5c2. The separate 0.31 mM value applies
to dITP. Retain one phosphate and the purine on IMP, with the other
two phosphates released together. IMPDH1 and nucleotidases now draw
on the additional IMP. Water, protons and Mg availability buffered.

MAR07880 RHEA:29384. Compare IMPDH1 substrate and PNP hypoxanthine
production after adding a dITP pulse. Each dITP yields dIMP and PPi.
NT5C releases Pi which PNP can use to separate base and deoxyribose.
"""

from runs.contributions.l09_turnover import shared_draws
from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_nt5c import active as nt5c
from runs.contributions.l10_ada1 import di
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nt5c_dc import dump, dtmp, dcmp, dgmp, damp
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class InosineTriphosphatase(Component):
    source = (
        "Assume 1/T maximal turnover at saturating ITP as for NT5C2. "
        "PMID 11278832 dITP midpoint 3.1 U at same local scale. "
        "Assume competitive substrates with equal maximal rates."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _ribo = substrate / (5.1 * U)
    _deoxy = deoxy / (3.1 * U)
    _free = turnover * enzyme / (1 + _ribo + _deoxy)
    sanitize = cycle(
        rate=_free * _deoxy,
        per_cycle=[spend(1, deoxy), form(1, mono), form(1, released)], publish_extent=True,
    )
    recover = cycle(
        rate=_free * _ribo,
        per_cycle=[spend(1, substrate), form(1, product), form(1, released)],
        publish_extent=True,
    )


class DeoxyinosinateRelease(Component):
    source = (
        "Use Human-GEM Q8TCD5 assignment provisionally. Assume dIMP "
        "tracer cannot displace other substrates. Borrow dAMP 0.1/T "
        "and 1 U midpoint with residual capacity from l10_nt5c_dc."
    )
    sites: Stock = reads_amount(U)
    uracil: Stock = reads_amount(U)
    thymine: Stock = reads_amount(U)
    cytosine: Stock = reads_amount(U)
    guanine: Stock = reads_amount(U)
    adenine: Stock = reads_amount(U)
    source_pool: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    _free = sites * (1 * U) / (1 * U + uracil) * (2 * U) / (2 * U + thymine)
    release = cycle(
        rate=turnover * _free * source_pool / (1 * U + cytosine + guanine + adenine + source_pool),
        per_cycle=[spend(1, source_pool), form(1, nucleoside), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_itpa", U)
itp = cell.stock(cytosol, "itp", U)
ditp = cell.stock(cytosol, "ditp", U)
dimp = cell.stock(cytosol, "dimp", U)
reaction = InosineTriphosphatase(enzyme=active, substrate=itp, product=imp, released=ppi,
                                deoxy=ditp, mono=dimp)
# ITPA forms a 2-chain enzyme. Mature ITPA counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
itpa_assembly = homomer(
    "ITPA", cytosol, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=2 / U, loss=0.025 / T,
    source=("UniProtKB Q9BY32 (ITPA), RHEA:29399. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free ITPA chains for the assembly route.
expression_birth = expression_sources.supply(
    "ITPA", itpa_assembly.chain, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    DeoxyinosinateRelease(sites=nt5c, uracil=dump, thymine=dtmp, cytosine=dcmp,
                          guanine=dgmp, adenine=damp, source_pool=dimp, nucleoside=di, pi=phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, itp: 0 * U, ditp: 0 * U, dimp: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *itpa_assembly.parts)
start.update(itpa_assembly.start)

parts = (*parts, *shared_draws(dimp))
