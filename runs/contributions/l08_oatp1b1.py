"""Human-GEM MAR11798. Follow the inward equation despite the
outward title. PMID 26383540 human OATP1B1 apparent Km 0.22 µM
for coproporphyrin III, distinct from isomer I or reduced CPOX
substrate. Use 1 µM/U for accessible extracellular pigment.

MAR10451, RHEA:50073. Resolve a separate canalicular sink for
tauroursodeoxycholate (TUDCA). PMC5218478 Table 1 gives 5.2 µM
OATP1B1 apparent uptake Km in HEK293 cells. Use 1 µM/U.
Compare pigment recapture and bicarbonate use with changing
sinusoidal TUDCA. Sum salt across three pools and debit one ATP
per canalicular delivery per GEM. No return from bile in this pulse.

MAR10452, RHEA:50069. Add glycoursodeoxycholate (GUDCA)
using the same Table 1 uptake Km 2.6 µM and relative uptake
Vmax 3.7/10.5 (pmol/min/mg). Normalize both to TUDCA and
assume equal BSEP kinetics. Compare TUDCA retained at fixed
input as GUDCA competes on both membranes. Track salts separately.

MAR01868, RHEA:50057. PMID 12404240 reports apparent human
BSEP Km of 11.1 µM for glycocholate (GCA) and 11.9 µM for TUDCA
in Sf9 membranes. Assign GUDCA the latter scale. Use Suga Table 1
above for GCA sinusoidal entry (14.7 µM and 3.5 pmol/min/mg).
Vary GCA return and compare canalicular TUDCA delivery. Track GCA
in all three pools separately from peroxisomal BAAT product.
No assumed peroxisomal exit or portal recycling delay.

MAR01870, RHEA:50053. Use the same two studies for taurocholate
(TCA), 10.6 µM uptake Km and 2.6 pmol/min/mg Vmax for OATP1B1,
7.9 µM Km for BSEP. Compare glycocholate retained at equal
interstitial GCA and varying TCA. One ATP supplies each TCA
export, with all four conjugates sharing one BSEP capacity.

MAR01872, RHEA:50065. Taurochenodeoxycholate uses the measured
OATP1B1 Km 2.9 µM and Vmax 4.3 pmol/min/mg (PMC5218478), with
BSEP Km 4.8 µM (PMID 12404240). Test the effect on taurocholate
export of high occupancy at low relative entry capacity. Sum the
three taurochenodeoxycholate pools and one ADP per net secretion.

MAR01874, RHEA:50061. GCDCA uses OATP1B1 Km 9.6 µM and Vmax
17.1 pmol/min/mg (PMC5218478). Choose 4.6 µM BSEP midpoint
within the reported 1.7–7.5 µM range (PII S0928098718300071).
Follow GCDCA in sinusoid, cytosol and bile separately from BAAT
product. Compare TCDCA efflux at fixed TCDCA uptake drive as the
input glycine conjugate varies.

MAR10020, RHEA:50081. Use Suga Table 1 (PMC5218478) TDCA
uptake Km 13.6 µM and Vmax 14.8 pmol/min/mg, with reported
BSEP Km 34.4 µM (PII S0928098718300071). Compare retained
TDCA and TCDCA at equal sinusoidal inputs and varying BSEP.
Keep their distinct hydroxyl positions explicit by conserving
each conjugate independently across its three compartments.

PMID 19129463 reports bicarbonate efflux with OATP uptake in CHO
cells. Treat one bicarbonate per pigment as a reconstruction
assumption, not a measured coupling ratio for this substrate.
MAR08658 adds unconjugated cholate. PMC5218478 Table 1,
OATP1B1 uptake Km 47.1 µM and Vmax 13.3 pmol/min/mg.
PMID 15297262 rat Ntcp/Bsep in polarized MDCK cells supports
vectorial transport. Use weaker human BSEP affinity as a sensitivity
case, tenfold GCA midpoint. Compare UGT2A2 access and TCA secretion.
Sum plasma, cytosolic, CA-24G and biliary forms independently of GCA.
MAR06104. PMID 11134001, recombinant human OATP1B1 in HEK293,
bilirubin diglucuronide uptake Km 0.28 µM. Use 1 µM/U and the
coproporphyrin rate scale. Retain the bicarbonate approximation,
omitting obligatory GSH as for OATP1B3 (PMID 17412826). Compare
MRP2 output after MRP3 release as hepatic recapture competes with
cholate. Count both glucuronates through ER, cytosol, plasma and bile.

MAR06107. Same HEK293 study reports 0.10 µM for the monoester.
Compare second glucuronidation after recapture versus direct MRP2
export as sinusoidal diester varies. Count one bicarbonate per
monoester returned and one glucuronate before further processing.

MAR06132. Use physiological estrone sulfate and bicarbonate.
PMC2788284 Table I, wild-type human OATP1B1 HEK293 uptake,
Km 0.22 and 312 µM, Vmax 25 and 298 pmol/min/normalized mg.
Use 100 µM/U as for OATP5A1. Partition total capacity in this
ratio and assume other substrates see both modes equally.
Compare bilirubin recapture as external sulfate ester varies.
Track intact ester on both sides and one bicarbonate per uptake.

MAR06135. IJMS 2023 24 9926 Table 4 (refs 65–66), human
OATP1B1 DHEAS Km 22 µM at assumed 100 µM/U. Use the same
1/T saturated scale on both modes. Compare ER STS cleavage with
changing bilirubin conjugate entry at fixed OATP2B1. Track intact
sulfate ester and liberated sulfate. One bicarbonate exits per trip.

MAR10101. Human Phenome Data Elements PDE030003364.1 identifies
taurohyocholate. Model a finite C24 conjugate pulse competing
with taurocholate at BSEP per Human-GEM. Borrow taurocholate
7.9 µM as a sensitivity estimate for its 6-hydroxyl regioisomer.
No assumed rate of formation or relation to the C27 THCA pool.
Compare retained TCA with varying taurohyocholate and count
one taurine per conjugate and one ATP per biliary export.

MAR10103. PMC2823065 notes weak BSEP affinity for free acids.
Borrow the free cholate 111 µM sensitivity estimate for HCA.
Compare free and conjugated delivery as in l08_hyocholate.

At fixed bath pigment compare CAD substrate as transporter varies.
Count both pigment pools across ABCB6 export and uptake, and one
opposing bicarbonate per entry. Shared exterior represents sinusoidal
space in this conditional comparison. No claim of red-cell uptake.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions.l08_oatp2b1 import outside as dheas_out, dheas
from runs.contributions.l08_oatp5a1 import external as e1s_out, internal as e1s
from runs.contributions.l08_mrp2_pigment import blood, cyt, available, plasma
from runs.contributions.l05_ca24g import cholate
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_abcb6 import inside, exported
from runs.contributions.l12_slc26a3 import bicarbonate, outside
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PigmentCapture(Component):
    source = (
        "Assume independent saturation, 1 U bicarbonate midpoint, "
        "1/T maximum as in OATP1A2, fixed pH and no additional "
        "anions over a short inward pulse. Countercharge buffered."
    )
    mono_out: Stock = reads_amount(U)
    mono_in: Stock = reads_amount(U)
    bmg_half = parameter(0.10 * U, within=(0.001, 1000))
    precursor: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    steroid_half = parameter(0.22 * U, within=(0.001, 1000))
    hormone: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    tight = parameter(0.0022 * U, within=(0.0001, 1000))
    weak = parameter(3.12 * U, within=(0.001, 1000))
    plasma: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    bdg_half = parameter(0.28 * U, within=(0.001, 1000))
    sites: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gly_bath: Stock = reads_amount(U)
    gly_acid: Stock = reads_amount(U)
    tca_bath: Stock = reads_amount(U)
    tca_acid: Stock = reads_amount(U)
    tca_half = parameter(10.6 * U, within=(0.001, 1000))
    tcdca_bath: Stock = reads_amount(U)
    tcdca_acid: Stock = reads_amount(U)
    tcdca_half = parameter(2.9 * U, within=(0.001, 1000))
    gcdca_bath: Stock = reads_amount(U)
    gcdca_acid: Stock = reads_amount(U)
    gcdca_half = parameter(9.6 * U, within=(0.001, 1000))
    ca_bath: Stock = reads_amount(U)
    ca_acid: Stock = reads_amount(U)
    ca_half = parameter(47.1 * U, within=(0.001, 1000))
    tdca_bath: Stock = reads_amount(U)
    tdca_acid: Stock = reads_amount(U)
    tdca_half = parameter(13.6 * U, within=(0.001, 1000))
    ga_bath: Stock = reads_amount(U)
    ga_acid: Stock = reads_amount(U)
    ga_half = parameter(14.7 * U, within=(0.001, 1000))
    gly_half = parameter(2.6 * U, within=(0.001, 1000))
    salt_half = parameter(5.2 * U, within=(0.001, 1000))
    half = parameter(0.22 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _load = (
        1 + precursor / steroid_half + mono_out / bmg_half + plasma / bdg_half + external / half + bath / salt_half + gly_bath / gly_half
        + tca_bath / tca_half
        + tcdca_bath / tcdca_half
        + gcdca_bath / gcdca_half
        + tdca_bath / tdca_half + ga_bath / ga_half + ca_bath / ca_half
    )
    _supply = turnover * sites * bi / (1 * U + bi)
    _high = _supply * (25 / 323) / (_load + hormone / tight)
    _low = _supply * (298 / 323) / (_load + hormone / weak)
    _capacity = _high + _low
    steroid_entry = cycle(
        rate=_capacity * precursor / steroid_half,
        per_cycle=[move(1, precursor, captured), move(1, bi, bo)], publish_extent=True,
    )
    hormone_entry = cycle(
        rate=_high * hormone / tight + _low * hormone / weak,
        per_cycle=[move(1, hormone, delivered), move(1, bi, bo)], publish_extent=True,
    )
    recapture_mono = cycle(
        rate=_capacity * mono_out / bmg_half,
        per_cycle=[move(1, mono_out, mono_in), move(1, bi, bo)], publish_extent=True,
    )
    recapture = cycle(
        rate=_capacity * plasma / bdg_half,
        per_cycle=[move(1, plasma, conjugate), move(1, bi, bo)], publish_extent=True,
    )
    ca_uptake = cycle(
        rate=_capacity * (13.3 / 10.5) * ca_bath / ca_half,
        per_cycle=[move(1, ca_bath, ca_acid), move(1, bi, bo)], publish_extent=True,
    )
    tca_uptake = cycle(
        rate=_capacity * (2.6 / 10.5) * tca_bath / tca_half,
        per_cycle=[move(1, tca_bath, tca_acid), move(1, bi, bo)], publish_extent=True,
    )
    tcdca_uptake = cycle(
        rate=_capacity * (4.3 / 10.5) * tcdca_bath / tcdca_half,
        per_cycle=[move(1, tcdca_bath, tcdca_acid), move(1, bi, bo)], publish_extent=True,
    )
    gcdca_uptake = cycle(
        rate=_capacity * (17.1 / 10.5) * gcdca_bath / gcdca_half,
        per_cycle=[move(1, gcdca_bath, gcdca_acid), move(1, bi, bo)], publish_extent=True,
    )
    tdca_uptake = cycle(
        rate=_capacity * (14.8 / 10.5) * tdca_bath / tdca_half,
        per_cycle=[move(1, tdca_bath, tdca_acid), move(1, bi, bo)], publish_extent=True,
    )
    ga_uptake = cycle(rate=_capacity * (3.5 / 10.5) * ga_bath / ga_half,
                      per_cycle=[move(1, ga_bath, ga_acid), move(1, bi, bo)], publish_extent=True)
    gly_uptake = cycle(rate=_capacity * (3.7 / 10.5) * gly_bath / gly_half,
                       per_cycle=[move(1, gly_bath, gly_acid), move(1, bi, bo)], publish_extent=True)
    # Assume the same counterion and maximal turnover as pigment.
    uptake = cycle(rate=_capacity * bath / salt_half,
                   per_cycle=[move(1, bath, acid), move(1, bi, bo)], publish_extent=True)
    capture = cycle(
        rate=_capacity * external / half,
        per_cycle=[move(1, external, internal), move(1, bi, bo)], publish_extent=True,
    )


class BileSaltExport(Component):
    source = (
        "Assume 1/T turnover as for sinusoidal uptake, 1 U ATP midpoint, "
        "buffered H+ and solvent, and a short forward pulse."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    gly_bile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hca: Stock = reads_amount(U)
    hca_bile: Stock = reads_amount(U)
    thca: Stock = reads_amount(U)
    thca_bile: Stock = reads_amount(U)
    thca_half = parameter(7.9 * U, within=(0.001, 1000))
    tca: Stock = reads_amount(U)
    tca_bile: Stock = reads_amount(U)
    tca_half = parameter(7.9 * U, within=(0.001, 1000))
    tcdca: Stock = reads_amount(U)
    tcdca_bile: Stock = reads_amount(U)
    tcdca_half = parameter(4.8 * U, within=(0.001, 1000))
    gcdca: Stock = reads_amount(U)
    gcdca_bile: Stock = reads_amount(U)
    gcdca_half = parameter(4.6 * U, within=(0.001, 1000))
    ca: Stock = reads_amount(U)
    ca_bile: Stock = reads_amount(U)
    ca_half = parameter(111 * U, within=(0.001, 1000))
    tdca: Stock = reads_amount(U)
    tdca_bile: Stock = reads_amount(U)
    tdca_half = parameter(34.4 * U, within=(0.001, 1000))
    ga: Stock = reads_amount(U)
    ga_bile: Stock = reads_amount(U)
    ga_half = parameter(11.1 * U, within=(0.001, 1000))
    half = parameter(11.9 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * active * atp / (1 * U + atp) / (
        1 + thca / thca_half
        + (substrate + gly) / half + tca / tca_half + tcdca / tcdca_half + gcdca / gcdca_half + tdca / tdca_half + ga / ga_half + (ca + hca) / ca_half
    )
    ca_export = cycle(
        rate=_available * ca / ca_half,
        per_cycle=[move(1, ca, ca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    hca_export = cycle(
        rate=_available * hca / ca_half,
        per_cycle=[move(1, hca, hca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    thca_export = cycle(
        rate=_available * thca / thca_half,
        per_cycle=[move(1, thca, thca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    tca_export = cycle(
        rate=_available * tca / tca_half,
        per_cycle=[move(1, tca, tca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    tcdca_export = cycle(
        rate=_available * tcdca / tcdca_half,
        per_cycle=[move(1, tcdca, tcdca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    gcdca_export = cycle(
        rate=_available * gcdca / gcdca_half,
        per_cycle=[move(1, gcdca, gcdca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    tdca_export = cycle(
        rate=_available * tdca / tdca_half,
        per_cycle=[move(1, tdca, tdca_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    ga_export = cycle(
        rate=_available * ga / ga_half,
        per_cycle=[move(1, ga, ga_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    gly_export = cycle(
        rate=_available * gly / half,
        per_cycle=[move(1, gly, gly_bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    export = cycle(
        rate=_available * substrate / half,
        per_cycle=[move(1, substrate, bile), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


ca_in = cell.stock(cytosol, "sinusoidal_cholate", U)
ca_out = cell.stock(cytosol, "canalicular_cholate", U)
free_hca = cell.stock(cytosol, "hyocholate", U)
hca_out = cell.stock(cytosol, "canalicular_hyocholate", U)
taurohyo = cell.stock(cytosol, "taurohyocholate", U)
taurohyo_out = cell.stock(cytosol, "canalicular_taurohyocholate", U)
tca_in = cell.stock(cytosol, "sinusoidal_tca", U)
tca = cell.stock(cytosol, "taurocholate", U)
tca_out = cell.stock(cytosol, "canalicular_tca", U)
tcdca_in = cell.stock(cytosol, "sinusoidal_tcdca", U)
tcdca = cell.stock(cytosol, "taurochenodeoxycholate", U)
tcdca_out = cell.stock(cytosol, "canalicular_tcdca", U)
gcdca_in = cell.stock(cytosol, "sinusoidal_gcdca", U)
gcdca = cell.stock(cytosol, "glycochenodeoxycholate", U)
gcdca_out = cell.stock(cytosol, "canalicular_gcdca", U)
tdca_in = cell.stock(cytosol, "sinusoidal_tdca", U)
tdca = cell.stock(cytosol, "taurodeoxycholate", U)
tdca_out = cell.stock(cytosol, "canalicular_tdca", U)
gca_in = cell.stock(cytosol, "sinusoidal_gca", U)
gca = cell.stock(cytosol, "glycocholate", U)
gca_out = cell.stock(cytosol, "canalicular_gca", U)
gly_in = cell.stock(cytosol, "sinusoidal_gudca", U)
gudca = cell.stock(cytosol, "gudca", U)
gly_out = cell.stock(cytosol, "canalicular_gudca", U)
sinusoid = cell.stock(cytosol, "sinusoidal_tudca", U)
tudca = cell.stock(cytosol, "tudca", U)
bile = cell.stock(cytosol, "canalicular_tudca", U)
bsep = cell.stock(cytosol, "canalicular_abcb11", U)
surface = cell.stock(cytosol, "sinusoidal_slco1b1", U)
route = PigmentCapture(sites=surface, external=exported, internal=inside, bi=bicarbonate, bo=outside,
                      precursor=dheas_out, captured=dheas,
                      hormone=e1s_out, delivered=e1s,
                      plasma=blood, conjugate=cyt, mono_out=plasma, mono_in=available,
                      bath=sinusoid, acid=tudca, gly_bath=gly_in, gly_acid=gudca,
                      tca_bath=tca_in, tca_acid=tca,
                      tcdca_bath=tcdca_in, tcdca_acid=tcdca,
                      gcdca_bath=gcdca_in, gcdca_acid=gcdca,
                      tdca_bath=tdca_in, tdca_acid=tdca,
                      ga_bath=gca_in, ga_acid=gca, ca_bath=ca_in, ca_acid=cholate).named("oatp1b1_pigmentcapture")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    Access(pool=dheas_out).named("external_dheas_access"),
    Access(pool=cholate).named("cytosolic_cholate_access"),
    BileSaltExport(active=bsep, substrate=tudca, bile=bile, atp=atp_c, adp=adp_c, pi=phosphate_c,
                   gly=gudca, gly_bile=gly_out,
                   hca=free_hca, hca_bile=hca_out,
                   thca=taurohyo, thca_bile=taurohyo_out,
                   tca=tca, tca_bile=tca_out,
                   tcdca=tcdca, tcdca_bile=tcdca_out,
                   gcdca=gcdca, gcdca_bile=gcdca_out,
                   tdca=tdca, tdca_bile=tdca_out, ga=gca, ga_bile=gca_out,
                   ca=cholate, ca_bile=ca_out),
    synthesis(bsep, 0 * U / T, source="Optional canalicular ABCB11 delivery."),
    degradation(bsep, 0.1 / T, source=(
        "Borrow OATP1B1 10 T residence. Human hepatocyte ABCB11 half-lives "
        "103 and 137 h (PMID 29449567) do not calibrate surface T.")),
    synthesis(surface, 0 * U / T, source="Optional hepatic surface pulse."),
    degradation(surface, 0.1 / T, source="Borrow OATP1A2 effective surface residence."),
    SharedDraw(pool=tcdca).named("cytosol_taurochenodeoxycholate_shared_draw"),
)
start: dict[Stock, Quantity] = {
    free_hca: 0 * U, hca_out: 0 * U,
    taurohyo: 0 * U, taurohyo_out: 0 * U,
    ca_in: 0 * U, ca_out: 0 * U,
    tca_in: 0 * U, tca: 0 * U, tca_out: 0 * U,
    tcdca_in: 0 * U, tcdca: 0 * U, tcdca_out: 0 * U,
    gcdca_in: 0 * U, gcdca: 0 * U, gcdca_out: 0 * U,
    tdca_in: 0 * U, tdca: 0 * U, tdca_out: 0 * U,
    **{s: 0 * U for s in (surface, sinusoid, tudca, bile, bsep, gly_in, gudca, gly_out, gca_in, gca, gca_out)},
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=gcdca).named("bl_l08_oatp1b1_gcdca_access"),
    SharedDemand(pool=gudca).named("bl_l08_oatp1b1_gudca_access"),
    SharedDemand(pool=tdca).named("bl_l08_oatp1b1_tdca_access"),
    SharedDemand(pool=tudca).named("bl_l08_oatp1b1_tudca_access"),
)
