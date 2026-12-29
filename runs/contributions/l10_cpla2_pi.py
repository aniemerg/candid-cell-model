"""ER cPLA2alpha opens the PI acyl cycle and hands LPI to MBOAT7 or export.

Reactome R-HSA-1482825, ER membrane. PI plus water gives 1-acyl LPI
and a long-chain fatty acid. The catalyst set is PLA2G4A, PLA2G4D,
PLA2G4F, PLAAT3 or PLBD1 (PMID 20705608, 18614531, 19019078). Select
calcium-recruited PLA2G4A, already supplied by l11_pla2g4a. Leave
PLBD1 out. The cell holds it as lumenal lysosomal LyLAP in l09_abcb9
(PMID 40146846), away from ER PI. The other alternatives add no
distinct stock here. Restrict the pulse to sn-2 arachidonoyl PI.

Limits. Calcium sets the ER-recruited share of one mobile cPLA2alpha
pool that Golgi PC hydrolysis also draws on. ER PI is shared with
PITPNA, PITPNB, PITPNC1, SCP2 and GPI initiation. Next uses. Free
arachidonate reaches ALOX12. LPI is reacylated by MBOAT7 (R-HSA-
1482598) with arachidonoyl-CoA that LPCAT3 also spends, or leaves
through optional surface ABCC1 to the external pool read by GPR55.

Optional context. Supply mobile cPLA2alpha, ER PI and a calcium
pulse. Compare LPI retained, PI restored and arachidonoyl PC made
at 0 and 1 U MBOAT7, and external LPI with and without ABCC1. One
glycerol-inositol backbone per PI, LPI or exported LPI. One C20 per
released arachidonate and per reacylation. One cycle turns one
arachidonoyl-CoA into free acid and CoA. No reactivation step here.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_gpr55 import lpi as outside
from runs.contributions.l01_naa80 import coa
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l08_mrp1 import active as abcc1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_alox12 import acid
from runs.contributions.l11_pla2g4a import free as mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErPiHydrolysis(Component):
    source = (
        "R-HSA-1482825. PMID 20705608, vesicle assays of cPLA2 isoforms. "
        "Evans et al. 2001, J Biol Chem 276:30150, MDCK cells, saw Golgi "
        "translocation near 100-125 nM calcium and ER and perinuclear "
        "translocation at 210-280 nM. Borrow that twofold ratio as a 2 U "
        "midpoint against the 1 U Golgi midpoint of l11_pla2g4a, with its "
        "1/T recruitment, 2 T residence, 1/(U T) hydrolysis and nondepleting "
        "calcium binding. Tissue PI is mostly 1-stearoyl-2-arachidonoyl "
        "(D'Souza and Epand 2014, Biochim Biophys Acta 1838:1501). Assume "
        "half of the unspeciated ER PI is eligible, since cultured cells "
        "are less enriched. Water and protons buffered. The enzyme is "
        "retained and returns to the mobile pool on release."
    )
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    midpoint = parameter(2 * U, within=(0.001, 1000))
    association = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    eligibility = parameter(0.5, within=(0, 1))
    bind = flow(source=enzyme, target=recruited,
                rate=association * enzyme * signal / (midpoint + signal))
    detach = flow(source=recruited, target=enzyme, rate=release * recruited)
    cleave = cycle(rate=activity * eligibility * recruited * substrate,
                   per_cycle=[move(1, substrate, product), form(1, acid)], publish_extent=True)


class LpiReacylation(Component):
    source = (
        "R-HSA-1482598. PMID 18772128 identifies MBOAT7 as the human "
        "neutrophil LPI acyltransferase selective for arachidonoyl-CoA. "
        "Borrow the matched 1/(U U T) of LPCAT3 in l01_fads1 so that the "
        "two acyltransferases differ only by their acceptor. No measured "
        "turnover number used."
    )
    enzyme: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    acylate = cycle(rate=transfer * enzyme * lyso * acyl,
                    per_cycle=[spend(1, acyl), move(1, lyso, lipid), form(1, released)],
                    publish_extent=True)


class LpiExport(Component):
    source = (
        "Pineiro et al. 2011, Oncogene 30:142, report that cPLA2-derived "
        "LPI leaves PC-3 cells through ABCC1 and signals through GPR55. "
        "Tumor line context, borrowed for the transport step only. Assume "
        "fast movement of the lysolipid from ER to the carrier, a 1 U LPI "
        "midpoint, and the 1/T maximum, 1 U ATP midpoint and one ATP per "
        "export of l08_mrp1. Competition with glutathione and sulfated "
        "bile salt on the same carrier is ignored at low LPI load."
    )
    carrier: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    export = cycle(rate=turnover * carrier * atp / (1 * U + atp) * lyso / (half + lyso),
                   per_cycle=[move(1, lyso, outside), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


recruited = cell.stock(cytosol, "er_active_pla2g4a", U)
lpi = cell.stock(cytosol, "er_1_acyl_lpi", U)
mboat7 = cell.stock(cytosol, "er_active_mboat7", U)
parts: tuple[Component, ...] = (
    ErPiHydrolysis(enzyme=mobile, recruited=recruited, signal=calcium, substrate=er_pi,
                   product=lpi, acid=acid).named("l10_cpla2_pi_hydrolysis"),
    LpiReacylation(enzyme=mboat7, lyso=lpi, acyl=acyl, lipid=er_pi,
                   released=coa).named("l10_mboat7_lpi_reacylation"),
    LpiExport(carrier=abcc1, lyso=lpi, outside=outside, atp=atp_c, adp=adp_c,
              pi=phosphate_c).named("l10_abcc1_lpi_export"),
    Access(pool=lpi).named("l10_cpla2_pi_lpi_access"),
    synthesis(mboat7, 0.05 * U / T, source="Assume active supply balancing 1 U, as for LPCAT3."),
    degradation(mboat7, 0.05 / T, source="Assume slow retirement over 20 T, as for LPCAT3."),
)
# cPLA2alpha supply and loss stay with l11_pla2g4a, acting on the mobile form.
# No ER-recruited enzyme or LPI before the calcium pulse.
start: dict[Stock, Quantity] = {recruited: 0 * U, lpi: 0 * U, mboat7: 1 * U}
