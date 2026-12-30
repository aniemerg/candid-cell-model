"""Spatacsin and spastizin pair before they join AP-5 for lysosome reformation.

Complex Portal CPX-26503 (ECO:0000353; lysosome and late endosome):
SPG11 Q96JI7(1), ZFYVE26 Q68DK2(1) and two Zn2+ held by ZFYVE26. The
two alpha-solenoids intertwine head to head. ZFYVE26 binds AP-5 and
is thought to be needed for SPG11 to reach the membrane. PMID
40175557 (cryo-EM structure, PDB 8YAD): the AP5:SPG11:SPG15 complex
remodels membrane. PMID 25365221 (human cultured cells): loss of
either protein depletes free lysosomes and leaves autolysosomes. No
assembly rate is reported.

The cell had the pair only as a supplied stock, spg11_spg15_sets in
l12_ap5b1_spg11, so neither protein could limit it. Add optional
pools of each protomer and their pairing into that stock. Pairing
is taken as stable, from the intertwined structure. The two zinc
ions are structural and counted inside the ZFYVE26 input. They are
not drawn from exchangeable zinc.

Which limits: the scarcer protomer. Pairing competes with loss of
the unpaired protomers, assumed faster than loss of assembled
machinery, so an excess of one protomer is wasted and does not wait
for its partner. No other assembly in the cell draws on SPG11 or
ZFYVE26 yet. The Beclin 1 contact of ZFYVE26 is not built, since no
free Beclin 1 pool of that kind exists. What the pair does is
already wired: with an AP-5 coat it becomes the reformation
machinery of l09_reformation, which turns spent autolysosome
capacity back into fusion-ready lysosomes, and which late endosomal
PI3P patches hold back in l09_spg11. AP-5 coat is the competing
demand one step down, shared with retrieval carriers in l08_ap5.
Silent without both protomer pulses.

Compare fusion-ready capacity and its return total at equal AP-5
across protomer ratios. Count SPG11 and ZFYVE26 once per set and per
machinery unit. Hepatocyte SPG11, 7.59e3 copies (PMID 35579278 EV2
Tab3 row 8205), is not mapped to U. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ap5b1_spg11 import spg
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolenoidPairing(Component):
    source = (
        "CPX-26503, PMID 40175557. Assumed 1/(U T) encounter and no "
        "dissociation of the intertwined pair. One of each per set."
    )
    spatacsin: Stock = reads_amount(U)
    spastizin: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=encounter * spatacsin * spastizin,
                 per_cycle=[spend(1, spatacsin), spend(1, spastizin), form(1, paired)],
                 publish_extent=True)


spatacsin = cell.stock(cytosol, "available_spg11", U)
spastizin = cell.stock(cytosol, "available_zfyve26", U)
parts: tuple[Component, ...] = (
    *(part for stock in (spatacsin, spastizin) for part in (
        synthesis(stock, 0 * U / T, source="Optional protomer input. No Translation makes it yet."),
        degradation(stock, 0.2 / T, source="Assume 5 T unpaired lifetime, half that of the machinery."),
    )),
    Access(pool=spatacsin).named("l09_available_spg11_access"),
    Access(pool=spastizin).named("l09_available_zfyve26_access"),
    SolenoidPairing(spatacsin=spatacsin, spastizin=spastizin,
                    paired=spg).named("l09_spg11_zfyve26_pairing"),
)
start: dict[Stock, Quantity] = {spatacsin: 0 * U, spastizin: 0 * U}


# ZFYVE26 (UniProt Q68DK2) supplies the cytosol pool read by SolenoidPairing.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ZFYVE26", spastizin, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
