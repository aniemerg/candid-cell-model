"""R-HSA-1482543. MGLL splits the DAGLA 2-MAG into a fatty acid and glycerol.

What limits the step is MGLL itself: Reactome's catalyst for this event is
an MGLL *dimer*, so only paired chains hydrolyze. Supply, loss and
association are tracked on the monomer, and catalysis reads the dimer, so
flux follows roughly the square of MGLL abundance rather than its first
power. Halving effective MGLL supply therefore costs more than half the
arachidonate reaching ALOX12.

The substrate is the surface 2-monoacylglycerol that l06_dagla makes from
the l05_bdkrb2 PLC pulse, so the whole route is conditional on receptor
occupancy: with no bradykinin pulse there is no DAG, no 2-MAG and no flux
here. The glycerol backbone joins the shared pool that GK (l03_gk) and
AQP3 (l08_aqp3) already draw on; the acyl chain joins free arachidonate,
which ALOX12 (l11_alox12) oxidizes to 12(S)-HPETE against free DHA.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l06_dagla import mono
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import acid as arachidonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MgllDimerAssembly(Component):
    source = (
        "Measured: UniProt Q99685 SUBUNIT, 'Homodimer'. Reactome "
        "R-HSA-1482543 names the catalyst 'monoacylglycerol lipase "
        "activity of MGLL dimer [endoplasmic reticulum membrane]', and the "
        "human MGL crystal structures behind it (Labar et al. 2010 "
        "ChemBioChem 11:218, PMID 19957260; Bertrand et al. 2010 J Mol Biol "
        "396:663, PMID 19962385; purified recombinant human enzyme) resolve "
        "the same protein. "
        "Assumed: both rate constants. No association or dissociation "
        "constant for the MGLL dimer was found, so take 0.5/(U T) pairing "
        "and 0.1/T separation, an illustrative 5 U equilibrium ratio that "
        "leaves most chains paired at unit abundance. Replace both with a "
        "measured Kd when one is available. Two chains make one dimer here, "
        "so one unit of dimer stands for two protein chains."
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


class MonoacylglycerolHydrolysis(Component):
    source = (
        "Measured: Reactome R-HSA-1482543 gives the material balance, "
        "2-monoglyceride (ChEBI:17389) plus water to glycerol "
        "(ChEBI:17754) and a fatty acid anion (ChEBI:28868), at the ER "
        "membrane. UniProt Q99685 lists 2-(5Z,8Z,11Z,14Z-eicosatetraenoyl)-"
        "glycerol among its catalytic activities. Dinh et al. 2004 Mol "
        "Pharmacol 66:1260 (PMID 15272052), RNA interference in HeLa cells, "
        "supports MGLL as the primary route for 2-arachidonoylglycerol, "
        "which is why this cell routes the chain rather than leaving it "
        "unresolved. Water is implicit. "
        "Borrowed: 1/T maximum turnover per dimer and 0.5 U half-saturation, "
        "the enzyme scale already used in l01_lipe and l05_ephx2. No human "
        "MGL Km or kcat for 2-AG is taken from the cited papers. "
        "Assumed: that the sn-2 chain of the DAGLA 2-MAG is arachidonoyl. "
        "l06_dagla carries no acyl identity, but its DAG comes from PLC "
        "cleavage of surface PI(4,5)P2 in l05_bdkrb2, and phosphoinositide "
        "sn-2 is predominantly arachidonoyl, so the released acid is sent to "
        "the free arachidonate pool. If that pool is later resolved into "
        "species, split this product instead of retargeting it. "
        "Also assumed: rapid access from the DAGLA site to ER MGLL, since "
        "this cell keeps one cytosolic handle per lipid species rather than "
        "separate ER and plasma-membrane leaflets, the same simplification "
        "l01_lipe makes for its ER monoacylglycerol. The dimer is retained."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * dimer * substrate / (half + substrate),
        per_cycle=[spend(1, substrate), form(1, chain), form(1, backbone)],
        publish_extent=True,
    )


monomer = cell.stock(cytosol, "mgll_monomer", U)
dimer = cell.stock(cytosol, "er_active_mgll_dimer", U)
# The 2-MAG pool is also spent by l10_pnpla2_2mag_to_dag, so its one policy
# lives with its owner l06_dagla; glycerol and free arachidonate already carry
# one policy each (l08_aqp3 and l08_fatp4) and are only formed here. The
# monomer is newly contested, by pairing and by its own first-order loss, so
# its one policy lives here.
parts: tuple[Component, ...] = (
    MgllDimerAssembly(monomer=monomer, dimer=dimer).named("l10_mgll_dimer_assembly"),
    MonoacylglycerolHydrolysis(dimer=dimer, substrate=mono, chain=arachidonate,
                               backbone=glycerol).named("l10_mgll_2mag_hydrolysis"),
    Access(pool=monomer).named("l10_mgll_monomer_access"),
    synthesis(monomer, 0.1 * U / T, source=(
        "Assumed: effective supply balancing 1 U of MGLL chains at the 0.1/T "
        "loss below. Lumps MGLL translation, ER arrival and maturation, which "
        "this cell does not model; replace with a Translation when MGLL mRNA "
        "is present. Supplying the monomer, not the dimer, keeps birth "
        "separate from assembly."
    )),
    degradation(monomer, 0.1 / T, source=(
        "Assumed: 10 T mean lifetime for the free chain, borrowed from the "
        "PNPLA2 and LIPE cohorts in l05_pnpla2 and l01_lipe. No measured MGLL "
        "half-life is used."
    )),
    degradation(dimer, 0.1 / T, source=(
        "Assumed: the same 10 T lifetime for the paired form, so protein is "
        "not trapped in the dimer. One unit lost here retires two chains, "
        "which this unit accounting does not return to the monomer pool. "
        "Replace if the dimer proves longer lived than the free chain."
    )),
)
start: dict[Stock, Quantity] = {monomer: 1 * U, dimer: 0 * U}

parts = (*parts, *shared_draws(dimer))
