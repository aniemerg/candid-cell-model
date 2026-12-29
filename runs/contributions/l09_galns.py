"""Track a terminal GalNAc-6-sulfate on short chondroitin fragments.

R03 P34059 GO:0043890 (IDA 243071) supports the 6-sulfatase step.
PMID 11707436 reports human HexA and HexS hydrolysis of the bis-sulfated
C6S-3 trisaccharide in vitro at acidic pH. Include direct HexA cleavage
as a competing fate, so a cut alone need not supply free GalNAc. Exclude
HexS from this limited comparison. Track the terminal sulfate only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import hexa, released
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ids import sulfate
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GalnsDimerization(Component):
    """R-HSA-1630304 names a GALNS oligomer, not the monomer, as the catalyst.

    Added when that event was wired. Both routes that use this enzyme, the
    chondroitin desulfation below and the keratan desulfation in
    l02_galns_keratan, read the free chain before this. With the pairing here
    they read the dimer, so sulfate release follows roughly the square of
    GALNS abundance in either chain, and the two chains compete for the paired
    form rather than for every chain present.
    """

    source = (
        "Measured: UniProt P34059 SUBUNIT, 'Homodimer'. Reactome "
        "R-HSA-1630304 names the catalyst a GALNS oligomer without giving a "
        "subunit count, so the UniProt dimer is what is used; the event's "
        "references, among them PMID 12888274 and PMID 9521684, cover the "
        "enzyme and its deficiency rather than an assembly constant. "
        "Assumed: both rate constants and that the oligomer is the dimer. "
        "No association or dissociation constant was found, so take "
        "0.5/(U T) pairing and 0.1/T separation, the placeholder pair also "
        "used for the MGLL dimer in l10_mgll and the CRYL1 dimer in "
        "l08_cryl1, an illustrative 5 U ratio leaving most chains paired at "
        "unit abundance. One unit of dimer stands for two protein chains. "
        "If Reactome's oligomer is larger than a dimer the stoichiometry "
        "here is the first thing to replace. Hepatocyte GALNS at 1.5e5 "
        "copies per cell (Niu et al., PMID 35579278) is total protein, says "
        "nothing about the paired fraction or the lysosomal share, and is "
        "not scaled to U."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    separation = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=pairing * monomer * monomer,
        per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True,
    )
    separate = cycle(
        rate=separation * dimer,
        per_cycle=[spend(1, dimer), form(2, monomer)], publish_extent=True,
    )


class ChondroitinProcessing(Component):
    source = (
        "R03 P34059 EC 3.1.6.4 and PMID 11707436. Borrow HexA's "
        "illustrative 1/(U T) cleavage scale for both glycosidase routes "
        "and for desulfation to make either order accessible. No measured "
        "rate equality implied. Assume permissive pH and excess water."
    )
    enzyme: Stock = reads_amount(U)
    hexosaminidase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    free_sugar: Stock = reads_amount(U)
    sulfated_sugar: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    bypass = parameter(1 / (U * T), nonnegative=True)
    uncover = cycle(
        rate=removal * enzyme * capped,
        per_cycle=[spend(1, capped), form(1, exposed), form(1, ion)],
        publish_extent=True,
    )
    cut = cycle(
        rate=cleavage * hexosaminidase * exposed,
        per_cycle=[spend(1, exposed), form(1, shorter), form(1, free_sugar)],
        publish_extent=True,
    )
    direct = cycle(
        rate=bypass * hexosaminidase * capped,
        per_cycle=[spend(1, capped), form(1, shorter), form(1, sulfated_sugar)],
        publish_extent=True,
    )


galns = cell.stock(lysosome, "active_galns", U)
dimer = cell.stock(lysosome, "galns_homodimer", U)
capped = cell.stock(lysosome, "chondroitin_galnac6s_ends", U)
exposed = cell.stock(lysosome, "chondroitin_galnac_ends", U)
shorter = cell.stock(lysosome, "chondroitin_trimmed_chains", U)
sulfated_sugar = cell.stock(lysosome, "released_galnac6s", U)
# The sulfatase is now the dimer, not the free chain. The dimer is drawn by
# separation, by its own loss and by the keratan capture in l02_galns_keratan,
# so its one allocation policy is here with its stock; the free chain already
# carries one, declared in that module before this change.
processing = ChondroitinProcessing(
    enzyme=dimer, hexosaminidase=hexa, capped=capped, exposed=exposed,
    shorter=shorter, ion=sulfate, free_sugar=released, sulfated_sugar=sulfated_sugar,
)
supply = synthesis(galns, 0.1 * U / T, source="Assume steady active delivery at 1 U.")
loss = degradation(galns, 0.1 / T, source="Borrow illustrative 10 T IDS lifetime.")
parts: tuple[Component, ...] = (
    processing, supply, loss, Access(pool=capped).named("chondroitin_access"),
    GalnsDimerization(monomer=galns, dimer=dimer).named("l10_galns_dimerization"),
    Access(pool=dimer).named("l10_galns_dimer_access"),
    degradation(dimer, 0.1 / T, source=(
        "Assume the same 10 T lifetime for the paired form as for the free chain "
        "above, so protein is not trapped in the dimer. One unit lost here retires "
        "two chains and does not return them to the free pool."
    )),
)
# Optional pulse. Only free GalNAc enters the existing GALK2 salvage path. The
# 1 U below is free chain, as before, and now has to pair before it works.
start: dict[Stock, Quantity] = {
    galns: 1 * U, dimer: 0 * U, capped: 0 * U, exposed: 0 * U, shorter: 0 * U,
    sulfated_sugar: 0 * U,
}
