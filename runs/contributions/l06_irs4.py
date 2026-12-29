"""O14654. At matched IGF1-active IGF1R vary IRS4 and compare the CRK
sets left free, CRK with C3G on endosomes and its RAP1A loading, and
CRK in Cas adhesions and on DAB1. The receptor marks IRS4 on tyrosine
and stays free. Marked IRS4 holds one CRK set through the CRK SH2
domain and returns it unchanged, so the second step that changes is
CRK reaching its other partners. Count one ATP per mark and one
phosphate per mark removed. Each held unit is one marked IRS4 and one
CRK set, counted in both totals.

Left out, not set to zero: PI3K and GRB2 on IRS4 (the IRS2 modules
already carry that route to PIP3 and no IRS4-specific rate is known),
the weaker CRKL contact, FGFR1, SOCS6, and the reported damping of
IRS1 and IRS2. INSR is not used as a kinase here, because muscle
IRS4 was not an insulin receptor substrate (PMID 12639902).
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_cas import crk
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_igf1r import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IgfMarking(Component):
    source = (
        "PMID 10531310 (Qu 1999, fibroblasts overexpressing IGF1R) "
        "IGF1 drives IRS4 tyrosine phosphorylation and IRS4 raises "
        "IGF1-induced proliferation. UniProt O14654 PTM, tyrosine "
        "phosphorylation in response to insulin and IGF1. No rate is "
        "reported. Borrowed: 0.1/(U U T) weak marking at unit active "
        "receptor and ATP from the IRS2 mark in l08_egfr_irs2. "
        "Assumed: one effective recruiting mark, the receptor is not "
        "held during transfer, and 0.1/T mark removal that absorbs "
        "unnamed tyrosine phosphatases. A CRK-held mark is protected."
    )
    receptor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(0.1 / (U * U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    prime = cycle(rate=marking * receptor * idle * atp,
                  per_cycle=[move(1, idle, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked, per_cycle=[move(1, marked, idle), form(1, pi)])


class CrkCapture(TransContact):
    source = (
        "PMID 11316748 (Karas 2001, cultured cells with IGF1R) "
        "IGF1 induces IRS4 binding to CRK-II. UniProt O14654 subunit, "
        "CRK binds the phosphorylated YXXM motifs and more strongly "
        "than CRKL. No affinity or residence time is reported. "
        "Assumed: 1:1, 1/(U T) capture and 2 T residence from the "
        "borrowed contact class. One CRK set of this cell stands "
        "for the CRK-II copy. A held set joins no other partner."
    )


# Owned here: resting, marked and CRK-holding IRS4. CRK sets keep their
# owner (l02_cas) and their one policy (the share in l01_dab1).
idle = cell.stock(cytosol, "irs4", U)
marked = cell.stock(cytosol, "tyrosine_marked_irs4", U)
held = cell.stock(cytosol, "tyrosine_marked_irs4_crk", U)
parts: tuple[Component, ...] = (
    IgfMarking(receptor=active, idle=idle, marked=marked, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l06_irs4_igf1r_marking"),
    CrkCapture(receptor=marked, sites=crk, occupied=held).named("l06_irs4_crk_capture"),
    Access(pool=idle).named("l06_irs4_idle_access"),
    Access(pool=marked).named("l06_irs4_marked_access"),
    synthesis(idle, 0 * U / T, source="Optional IRS4 supply. No Translation makes it yet."),
    degradation(idle, 0.05 / T, source=(
        "Assume 20 T free lifetime as for IRS2. Absorbs ASB4-directed "
        "proteasomal loss (PMID 21955513). Marked and held forms protected."
    )),
)
start: dict[Stock, Quantity] = {idle: 0 * U, marked: 0 * U, held: 0 * U}
