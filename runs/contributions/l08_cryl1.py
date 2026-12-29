"""Optional free L-gulonate pulse in cytosol.

Q9Y2S2 rows 771821–3 and 771825, RHEA:12889. PMC12337341, recombinant
human enzymes and NMR, links CRYL1 oxidation to C11orf54-mediated
decarboxylation. The experimental use of LDH recycling motivates tracking
the l06_ldh4 pair directly. No conversion of UDP-glucuronate into free
substrate is implied. Keep xylulose separate from its phosphorylated form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cryl1Dimerization(Component):
    """R-HSA-5661290 names a CRYL1 dimer, not the monomer, as the catalyst.

    Added when that event was wired. Before it, the oxidation below read the
    free CRYL1 pool directly, so a cell with any CRYL1 at all oxidized
    gulonate in proportion to it. With the pairing here the oxidation reads
    the dimer, so flux follows roughly the square of CRYL1 abundance: halving
    the supply costs more than half the 3-dehydro-L-gulonate, and so more
    than half the xylulose C11orf54 releases downstream.
    """

    source = (
        "Measured: UniProt Q9Y2S2 SUBUNIT, 'Homodimer'. Reactome "
        "R-HSA-5661290 names the catalyst a CRYL1 dimer. Ishikura et al. "
        "2005 J Biochem 137:303 (PMID 15809331), the event's reference, is "
        "the structural and functional characterization of rabbit and human "
        "L-gulonate 3-dehydrogenase behind both. UniProt also records that "
        "the enzyme uses NAD as its sole cosubstrate and is inactive with "
        "NADP, which is the pairing the oxidation below already had. "
        "Assumed: both rate constants. No association or dissociation "
        "constant for the CRYL1 dimer was found, so take 0.5/(U T) pairing "
        "and 0.1/T separation, the same placeholder pair used for the MGLL "
        "dimer in l10_mgll and the mixed hexamer in l10_nme3_hexamer, an "
        "illustrative 5 U ratio that leaves most chains paired at unit "
        "abundance. One unit of dimer stands for two protein chains. "
        "Hepatocyte CRYL1 at 5.62e5 copies per cell (Niu et al., PMID "
        "35579278) is total protein and does not say what fraction is "
        "paired, so it is not scaled to U."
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


class UronateOxidation(Component):
    source = (
        "NCBI Gene 51084 describes phosphate inhibition. Assume half "
        "activity at 1 U free Pi. Choose 1 T characteristic times for both "
        "steps at unit inputs without inhibition, lump cyclic and open "
        "keto-acid states, and neglect spontaneous loss and reverse flux "
        "over a short substrate pulse. Protons buffered."
    )
    dehydrogenase: Stock = reads_amount(U)
    decarboxylase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * dehydrogenase * substrate * oxidized / (1 + inhibition * inhibitor),
        per_cycle=[move(1, substrate, intermediate), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    cleave = cycle(
        rate=release * decarboxylase * intermediate,
        per_cycle=[spend(1, intermediate), form(1, pentose), form(1, carbon)],
        publish_extent=True,
    )


cryl1 = cell.stock(cytosol, "active_cryl1", U)
dimer = cell.stock(cytosol, "cryl1_homodimer", U)
c11orf54 = cell.stock(cytosol, "active_c11orf54", U)
gulonate = cell.stock(cytosol, "l_gulonate", U)
keto = cell.stock(cytosol, "3_dehydro_l_gulonate", U)
xylulose = cell.stock(cytosol, "l_xylulose", U)
# The dehydrogenase is now the dimer, not the free chain: R-HSA-5661290 names
# the dimer as catalyst and UniProt Q9Y2S2 calls CRYL1 a homodimer. The free
# chain is drawn by pairing and by its own loss, and the dimer by separation
# and by its own loss, so each carries one allocation policy, declared here
# with its stock. C11orf54 is unchanged and still reads as a monomer: no
# oligomeric state for it is claimed either way.
route = UronateOxidation(dehydrogenase=dimer, decarboxylase=c11orf54, substrate=gulonate,
                         intermediate=keto, pentose=xylulose, carbon=gas,
                         oxidized=nad, reduced=nadh, inhibitor=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    Cryl1Dimerization(monomer=cryl1, dimer=dimer).named("l10_cryl1_dimerization"),
    Access(pool=cryl1).named("l10_free_cryl1_access"),
    Access(pool=dimer).named("l10_cryl1_dimer_access"),
    degradation(dimer, 0.1 / T, source=(
        "Assume the same 10 T mean lifetime for the paired form as for the free "
        "chain below, so protein is not trapped in the dimer. One unit lost here "
        "retires two chains and does not return them to the free pool."
    )),
    *(p for enzyme in (cryl1, c11orf54) for p in (
        synthesis(enzyme, 0.1 * U / T, source="Illustrative balanced supply at 1 U activity."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime as for HSD17B13."),
    )),
)
# Add a 1 U gulonate pulse. Each C5 product contributes one CO2. The 1 U of
# CRYL1 below is free chain, as before, and now has to pair before it works.
start: dict[Stock, Quantity] = {
    cryl1: 1 * U, dimer: 0 * U, c11orf54: 1 * U, gulonate: 0 * U, keto: 0 * U, xylulose: 0 * U,
}
