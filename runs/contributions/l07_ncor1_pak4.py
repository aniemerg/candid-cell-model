"""O75376. PMC10435519 links PAK4 modification of NCoR1 at two
threonines to nuclear accumulation and PPARalpha binding in hepatic
models. Borrow the mouse dual-mark state without assigning human
positions. Restrict the responding receptor to the SUMO1 cohort of
l10_ppara (PMC2825392). Coincidence of both modifications is an
assumption. No claim of direct PAK4 action on the PDK4 promoter.

At matched PIAS4 and tagged PPARalpha, adding active PAK4 can
increase import and reduce the receptor available to drive PDK4
delivery, changing PDC phosphorylation. Count free precursor,
importing, nuclear and bound once each, two phosphates in each
post-transfer state and one SUMO1-PPARalpha per bound state.
Keep this new cytosolic pulse separate from preloaded nuclear
NCOR1 and retain marks over the import interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_pak4 import active, atp_c, adp_c
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NcorEntry(Component):
    source = (
        "Borrow PAK4-catenin effective 1/(U² T) writing and 1/T "
        "import. Pool two successive transfers at permissive ATP. "
        "Observe only phosphorylation-dependent extra import."
    )
    kinase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * precursor * donor,
                 per_cycle=[move(1, precursor, tagged), move(2, donor, spent)])
    enter = flow(source=tagged, target=available, rate=entry * tagged, publish_total=True)


class PhosphoMask(NucleosomeContact):
    source = "Borrow PparaMask unit association and 2 T residence. Model gain via availability alone."


precursor = cell.stock(cytosol, "import_competent_ncor1", U)
tagged = cell.stock(cytosol, "importing_dual_phospho_ncor1", U)
available = cell.stock(nucleus, "dual_phospho_ncor1", U)
bound = cell.stock(nucleus, "sumo1_ppara_dual_phospho_ncor1", U)
parts: tuple[Component, ...] = (
    NcorEntry(kinase=active, precursor=precursor, tagged=tagged, available=available,
              donor=atp_c, spent=adp_c),
    PhosphoMask(reader=available, free=marked, bound=bound),
    RemodelerAccess(pool=marked).named("sumo1_ppara_corepressor_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, tagged, available, bound)}
