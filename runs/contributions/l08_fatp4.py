"""Human-GEM MAR07156. PMID 17062637 supports fatty-acid uptake
driven by ER FATP4. Resolve net uptake into reversible access to
free oleate and ATP-dependent trapping on the cytosolic ER face.
No direct transmembrane carrier role assigned to FATP4.

MAR07157. PMID 15653672 supports C16:0 activation by purified
mouse FATP4. Assume shared human C16:0 and C18:1 access without
claiming dominant activity. Use l08_fabp1 palmitate passage and
competition with ACSL1. Compare CPT1 substrate during a mixed
pulse. Sum palmitate and palmitoyl-CoA separately from C18:1.

MAR07155 represents free oleate despite the title. Use the cytosolic
ER interface for delivery. PDB 1LFO resolves two oleates in rat
FABP1. Assume the same stoichiometry in human with sequential
loading and unloading at either face of the diffusion path. Count
two oleates on the fully loaded carrier. The fixed FABP1 cohort
can bind palmitate or oleate, omitting mixed complexes.

MAR07152, RHEA:51853. Extend ER trapping to linoleate on
the same site. Assume the same binding and transfer scales as
oleate for this conditional hepatic pulse. Compare CPT1 C18:2
delivery as C18:1 competes. Account separately for ACSL1 input,
one ATP to AMP and PPi, one CoA esterified per captured acid.

MAR09870. PMC2274961 murine FATP activities in yeast support C20:4
activation. Assume human FATP4 shares its 1 U binding scale and
turnover across these acids. Count the external C20:4 pulse and
PLA2G4A release into the same free pool. Compare ALOX12 access
and LPC reacylation as oleate rises.

MAR02272. JCI article 193099, ref 21, lysosomal phospholipid
catabolism supplies cytosolic fatty acids. Resolve a conditional
post-lipolysis C18:4 n-3 pulse with effective free acid passage
and ER activation. Extrapolate linoleate scales to this PUFA.
No evidence assumed for direct SLC27A5 lysosomal translocation.
Compare ELOVL5 extension at fixed FADS2 input with varying lysosomal
acid. Count C18:4 across both free pools, ester and elongated products.

At matched bath pulse compare LPC acylation and UCP4 ligand as
FATP4 increases. Sum oleate on both sides plus oleoyl-CoA, adding
LIPE and SCD5 input and accounting for downstream consumption.
Each activation consumes one free CoA and ATP, yielding AMP and PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fads1 import acyl as arachidonoyl
from runs.contributions.l11_alox12 import acid as arachidonate
from runs.contributions.l01_lipe import oleate
from runs.contributions.l03_linoleate_cpt import acid as linoleate, acyl as lin_coa
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_scd5 import coa, oleoyl
from runs.contributions.l05_pnpla2 import acyl_c, palmitate
from runs.contributions.l08_fabp1 import apo
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_stearidonoyl import sda
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OleateDelivery(Component):
    source = (
        "Borrow palmitate binding and dissociation scales on both "
        "sides, with rapid carrier diffusion and equal accessible "
        "volumes. Free oleate can also reach FATP4 directly. No "
        "translocation of FABP1 across the ER membrane."
    )
    free: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    first = cycle(rate=bind * free * empty, per_cycle=[move(1, empty, one), spend(1, free)])
    second = cycle(rate=bind * free * one, per_cycle=[move(1, one, two), spend(1, free)])
    back_one = cycle(rate=off * one, per_cycle=[move(1, one, empty), form(1, free)])
    back_two = cycle(rate=2 * off * two, per_cycle=[move(1, two, one), form(1, free)])
    load_er = cycle(rate=bind * local * empty, per_cycle=[move(1, empty, one), spend(1, local)])
    reload_er = cycle(rate=bind * local * one, per_cycle=[move(1, one, two), spend(1, local)])
    give_one = cycle(rate=off * one, per_cycle=[move(1, one, empty), form(1, local)], publish_extent=True)
    give_two = cycle(rate=2 * off * two, per_cycle=[move(1, two, one), form(1, local)], publish_extent=True)


class OleateTrapping(Component):
    source = (
        "Assume equal accessible volumes, rapid partition and protein "
        "binding implicit. Choose 1 T equilibration of the difference, "
        "and borrow dilute palmitate activation from l05_pnpla2. "
        "Count mature ER ligase sites with buffered Mg and protons."
    )
    bath: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    aa_o: Stock = reads_amount(U)
    aa_i: Stock = reads_amount(U)
    aa_coa: Stock = reads_amount(U)
    palm: Stock = reads_amount(U)
    palm_coa: Stock = reads_amount(U)
    # Assume equal 1 U acid midpoints and retain the ACSL1 dilute
    # coefficient. ATP and free CoA remain in the low-load regime.
    half = parameter(1 * U, within=(0.001, 1000))
    lumen: Stock = reads_amount(U)
    sda: Stock = reads_amount(U)
    sda_coa: Stock = reads_amount(U)
    lin: Stock = reads_amount(U)
    lin_ext: Stock = reads_amount(U)
    lin_coa: Stock = reads_amount(U)
    passage = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    inward = flow(source=bath, target=acid, rate=passage * bath, publish_total=True)
    outward = flow(source=acid, target=bath, rate=passage * acid, publish_total=True)
    _capacity = activity * ligase * free * donor * half / (half + acid + palm + local + aa_i + lin + sda)
    mobilize = flow(source=lumen, target=sda, rate=passage * lumen, publish_total=True)
    return_acid = flow(source=sda, target=lumen, rate=passage * sda, publish_total=True)
    trap_sda = cycle(
        rate=_capacity * sda,
        per_cycle=[move(1, free, sda_coa), spend(1, sda), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )
    aa_in = flow(source=aa_o, target=aa_i, rate=passage * aa_o, publish_total=True)
    aa_out = flow(source=aa_i, target=aa_o, rate=passage * aa_i, publish_total=True)
    trap_aa = cycle(
        rate=_capacity * aa_i,
        per_cycle=[move(1, free, aa_coa), spend(1, aa_i), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )
    trap_local = cycle(
        rate=_capacity * local,
        per_cycle=[move(1, free, ester), spend(1, local), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )
    lin_in = flow(source=lin_ext, target=lin, rate=passage * lin_ext, publish_total=True)
    lin_out = flow(source=lin, target=lin_ext, rate=passage * lin, publish_total=True)
    trap_lin = cycle(
        rate=_capacity * lin,
        per_cycle=[move(1, free, lin_coa), spend(1, lin), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )
    trap_palm = cycle(
        rate=_capacity * palm,
        per_cycle=[move(1, free, palm_coa), spend(1, palm), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )
    trap = cycle(
        rate=_capacity * acid,
        per_cycle=[move(1, free, ester), spend(1, acid), move(1, donor, released), form(1, phosphate)],
        publish_extent=True,
    )


one = cell.stock(cytosol, "fabp1_one_oleate", U)
two = cell.stock(cytosol, "fabp1_two_oleates", U)
local = cell.stock(cytosol, "er_surface_oleate", U)
active = cell.stock(cytosol, "er_fatp4", U)
aa_out = cell.stock(cytosol, "outside_arachidonate", U)
outside = cell.stock(cytosol, "outside_oleate", U)
lin_out = cell.stock(cytosol, "outside_linoleate", U)
lumen = cell.stock(lysosome, "stearidonic_acid", U)
free_sda = cell.stock(cytosol, "stearidonic_acid", U)
route = OleateTrapping(bath=outside, acid=oleate, ligase=active, free=coa, ester=oleoyl,
                       donor=atp_c, released=amp, phosphate=ppi, palm=palmitate, palm_coa=acyl_c, local=local,
                       lin=linoleate, lin_ext=lin_out, lin_coa=lin_coa,
                       lumen=lumen, sda=free_sda, sda_coa=sda,
                       aa_o=aa_out, aa_i=arachidonate, aa_coa=arachidonoyl)
# PMID 29449567 Data 2 row 4415, 55.11 and 55.325 h total protein
# in nondividing hepatocytes. Borrow the local 10 min/T convention
# of l03_cpt2_reverse for the mature ER cohort only.
loss = 0.693147 / (55.2175 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=free_sda).named("cytosolic_stearidonate_access"),
    # The FATP6 oleate entry in l08b_fatp6 draws the same bath as the
    # trapping route above. The bath had no allocation policy, so its
    # one policy is added here, where it is declared.
    Access(pool=outside).named("outside_oleate_access"),
    Access(pool=linoleate).named("cytosolic_linoleate_access"),
    OleateDelivery(free=oleate, local=local, empty=apo, one=one, two=two),
    Access(pool=arachidonate).named("cytosolic_arachidonate_access"),
    Access(pool=apo).named("free_fabp1_access"),
    Access(pool=one).named("fabp1_one_oleate_access"),
    Access(pool=two).named("fabp1_two_oleates_access"),
    Access(pool=local).named("er_surface_oleate_access"),
    synthesis(active, 0 * U / T, source="Optional pulse of pre-existing ER FATP4."),
    degradation(active, loss, source="Hepatocyte proxy as above."),
)
start: dict[Stock, Quantity] = {lumen: 0 * U, free_sda: 0 * U,
                                aa_out: 0 * U, one: 0 * U, two: 0 * U, local: 0 * U, active: 0 * U, outside: 0 * U, lin_out: 0 * U}
