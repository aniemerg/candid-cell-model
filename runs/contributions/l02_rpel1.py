"""Reversible pentose partition downstream of oxidative NADPH formation.

Q2QD12 rows 454879–80 (ISS, IEA), RHEA:13677, cytosol 454886.
UniProt Q2QD12 supports a putative metal-dependent epimerase by
similarity. Supply only a hypothetical metal-loaded cohort. No direct
NAD(P) turnover occurs in epimerization. The l10_pgls oxidative branch
retains its original two reduction events. RPIA (UniProt P49247) lets
ribulose compete for the ribose pool shared with ADP-ribose turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.bridge_supply import assemble_supply
from runs.contributions.l05_adprm import r5p
from runs.contributions.l10_pgls import ribulose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PentosePartition(Component):
    source = (
        "PMID 3826613, fed animal liver xylulose-5-P/ribulose-5-P "
        "ratio 1.48 ± 0.04. Borrow as an isolated stationary ratio, "
        "not a human equilibrium measurement. Assume a symmetric RPIA "
        "control and 1/T forward hazards at unit enzyme as in l10_pgls."
    )
    epimerase: Stock = reads_amount(U)
    isomerase: Stock = reads_amount(U)
    ru: Stock = reads_amount(U)
    xu: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    ratio = parameter(1.48, within=(0.001, 1000))
    epi = parameter(1 / (U * T), nonnegative=True)
    iso = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ru, capacity=limit * ru, grant=proportional)
    epimerize = flow(source=ru, target=xu, rate=epi * epimerase * ru, publish_total=True)
    reverse_epi = flow(source=xu, target=ru, rate=epi * epimerase * xu / ratio)
    isomerize = flow(source=ru, target=ri, rate=iso * isomerase * ru)
    reverse_iso = flow(source=ri, target=ru, rate=iso * isomerase * ri)


rpel1 = cell.stock(cytosol, "active_rpel1", U)
rpia = cell.stock(cytosol, "active_rpia", U)
xylulose = cell.stock(cytosol, "d_xylulose_5_phosphate", U)
route = PentosePartition(epimerase=rpel1, isomerase=rpia, ru=ribulose, xu=xylulose, ri=r5p)
parts: tuple[Component, ...] = (
    route,
    synthesis(rpel1, 0 * U / T, source="Optional pulse with no assumed constitutive supply."),
    synthesis(rpia, 0.1 * U / T, source="Illustrative balanced active supply."),
    *(degradation(s, 0.1 / T, source="Assume a 10 T lifetime.") for s in (rpel1, rpia)),
)
# Compare ribose supply at matched oxidative input with and without RPEL1.
# Count all three pentoses, including any hydrolysis input from l05_adprm.
start: dict[Stock, Quantity] = {rpel1: 0 * U, rpia: 1 * U, xylulose: 0 * U}


# Human RPEL1, UniProtKB 2026_04 Q2QD12. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q2QD12, RHEA:13677, inferred by similarity.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
rpel1_assembly, expression_birth = assemble_supply(
    parts, "RPEL1", rpel1, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="RPEL1 precursor loss is illustrative. UniProtKB Q2QD12 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
