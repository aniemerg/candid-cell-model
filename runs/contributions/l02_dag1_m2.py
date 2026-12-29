"""A brain-context DAG1 cohort draws on POMT, COPII and Golgi donors.

R-HSA-5615637. Use sites distinct from the M3-specific l10_pomgnt2
cohort. Count one representative site per exported molecule. Shared
POMT1:POMT2 initiates the site on the luminal ER face. Free Golgi
POMGNT1 supplies beta1,2 GlcNAc before MGAT5B adds beta1,6 GlcNAc
(PMID 14617637, glycan MS). Assume the assigned site is accessible
to both enzymes. Hold the resulting M2 branch before further extension.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l02_pomgnt1 import scaffold
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_pigb import MannoseTransfer, donor, pomt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreOneTransfer(Component):
    source = (
        "Q8WZA1 RHEA:54128, PMIDs 11709191 and 11742540. Borrow "
        "apparent Km 1.85 mM mannosylpeptide and 0.73 mM UDP-GlcNAc "
        "at assumed 1 mM/U for these two Golgi substrates. Approximate "
        "the selected DAG1 site by this peptide, assume independent "
        "saturation and adequate Mn. Normalize to 1 U/T at unit stocks."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    site_half = parameter(1.85 * U, within=(0.001, 1000))
    donor_half = parameter(0.73 * U, within=(0.001, 1000))
    turnover = parameter((2.85 * 1.73) / T, nonnegative=True)
    extend = cycle(
        rate=turnover * active * substrate / (site_half + substrate) * sugar / (donor_half + sugar),
        per_cycle=[move(1, substrate, product), move(1, sugar, released)], publish_extent=True,
    )


class StemRecognition(Component):
    source = (
        "PMC4995984 Table 1 and structures support POMGNT1 stem binding "
        "to core M1 glycopeptide. Assume one site held until dissociation, "
        "inaccessible to MGAT5B. For this single-site cohort ignore "
        "neighboring-site catalysis. Borrow FKTN docking rates, without "
        "interpreting catalytic Km as binding affinity."
    )
    stem: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    capture = cycle(rate=association * stem * site,
                    per_cycle=[move(1, site, occupied), spend(1, stem)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, site), form(1, stem)])


class OManExtension(Component):
    source = (
        "Q3V5L5 PMID 19846580 Table I. Recombinant GnT-Vb apparent Km "
        "0.56 mM for UDP-GlcNAc with octyl acceptor, 0.05 mM for the "
        "O-mannosyl glycopeptide acceptor in a separate assay. Assume "
        "1 mM/U as for POMGNT1 and combine the estimates provisionally. "
        "Assume permissive manganese. The in vitro pH optimum of 8 is "
        "not imposed on Golgi. Normalize to 1 U/T at unit stocks."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    site_half = parameter(0.05 * U, within=(0.001, 1000))
    donor_half = parameter(0.56 * U, within=(0.001, 1000))
    turnover = parameter((1.05 * 1.56) / T, nonnegative=True)
    extend = cycle(
        rate=turnover * active * substrate / (site_half + substrate) * sugar / (donor_half + sugar),
        per_cycle=[move(1, substrate, product), move(1, sugar, released)], publish_extent=True,
    )


bare = cell.stock(cytosol, "er_dag1_m2_eligible", U)
mannosylated = cell.stock(cytosol, "er_dag1_m2_oman", U)
loaded = cell.stock(cytosol, "copii_dag1_m2", U)
outbound = cell.stock(cytosol, "outbound_dag1_m2", U)
arrived = golgi_stock("dag1_m2_oman")
m1 = golgi_stock("dag1_core_m1")
m2 = golgi_stock("dag1_core_m2")
mgat5b = golgi_stock("active_mgat5b")
initiate = MannoseTransfer(active=pomt, donor=donor, carrier=dol_p, target_site=bare,
                           product=mannosylated).named("dag1_m2_initiation")
export = Budding(cargo=mannosylated, capacity=free, loaded=loaded, outbound=outbound,
                 arrived=arrived).named("dag1_m2_export")
occupied = golgi_stock("pomgnt1_dag1_m1")
recognition = StemRecognition(stem=scaffold, site=m1, occupied=occupied)
first = CoreOneTransfer(active=scaffold, substrate=arrived, product=m1, sugar=lumen,
                        released=udp).named("dag1_pomgnt1")
branch = OManExtension(active=mgat5b, substrate=m1, product=m2, sugar=lumen,
                       released=udp).named("dag1_mgat5b")
parts: tuple[Component, ...] = (
    initiate, export, first, recognition, branch,
    synthesis(mgat5b, 0.05 * U / T, source="Assume steady delivery at unit abundance."),
    degradation(mgat5b, 0.05 / T, source="Match POMGNT1 illustrative 20 T lifetime."),
)
# At equal positive Dol-P-Man and UDP-GlcNAc input compare M2 with or
# without competing GPI precursor. Count one carrier returned per initiation
# and M1 + occupied + 2*M2 UDP produced. Compare FKTN recruitment
# with and without stem capture at fixed M1 input. At matched M1 and
# 0.56 U UDP-GlcNAc vary MGAT5B and follow donor left for MFNG.
start: dict[Stock, Quantity] = {
    bare: 0 * U, mannosylated: 0 * U, loaded: 0 * U, outbound: 0 * U,
    arrived: 0 * U, m1: 0 * U, m2: 0 * U, mgat5b: 1 * U, occupied: 0 * U,
}
