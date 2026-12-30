"""R03 Q69YU5 482029 (IMP), 482033 (IDA). Model UQCC6 in inner
membrane COMB, indexed by matrix like l10_respiration. Mammalian work
https://www.sciencedirect.com/science/article/pii/S221112472201021X
places COMB protection before COMC-mediated hemylation and association
with nuclear subunits. Pool remaining partners excluding b hemes in finite
completion sets. Do not infer a direct complex IV reaction.
A completed unit now enters l03_rieske_processing before it
counts as active complex III.

GP-Q6UW78-0034551. PMID 25605331 supports both UQCC3 in complex III
assembly (IMP) and UQCC3 binding phosphatidic acid (IDA). UQCC3 was
held here as a free helper with no lipid requirement. A helper now
has to take one inner membrane phosphatidate of l03_crls1 before it
can convert a protected CYTB into COMC, and it gives the lipid back
when it leaves that complex. So complex III assembly competes with
cardiolipin synthesis for the same phosphatidate, and a membrane short
of it holds UQCC3 in the lipid-free form.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import translation as tr
from runs.contributions.l03_crls1 import pa
from runs.contributions.l03_fech import product as heme_b
from runs.expression_inventory import cytosol
from runs.contributions.l03_rieske_processing import unprocessed
from runs.expression_inventory import matrix
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class CYTBProtection(Component):
    source = (
        "Assume one available UQCC6-containing COMB site per protected chain. "
        "Each completed chain adds one late assembly unit, ignoring "
        "dimerization. Assume capture twice as fast as loss at unit COMB, "
        "and maturation on the 2 T timescale of other matrix assembly steps."
    )
    site: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    comc: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    uqcrb: Stock = reads_amount(U)
    uqcrq: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    decay = parameter(0.5 / T, nonnegative=True)
    completion = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * site * nascent,
                    per_cycle=[spend(1, site), spend(1, nascent), form(1, held)])
    lose = flow(source=nascent, target=retired, rate=decay * nascent)
    # Q6UW78 PMID 25008109, Q4G0I0 COMC annotation and
    # PMC6056720. UQCC3 joins UQCC1:2:4. Keep displaced 5:6
    # reserved for return to COMB. Assume 1 T per step at unit
    # partners except the two-heme insertion, normalized at 2 U.
    # No direct phosphatidic acid consumption or heme synthesis.
    loading = parameter(0.25 / (U * U * T), nonnegative=True)
    switch = cycle(rate=binding * held * helper,
                   per_cycle=[spend(1, held), spend(1, helper), form(1, comc)])
    charge = cycle(rate=loading * comc * heme * heme,
                   per_cycle=[spend(1, comc), spend(2, heme), form(1, loaded)],
                   publish_extent=True)
    recruit = cycle(rate=binding * loaded * uqcrq,
                    per_cycle=[spend(1, loaded), spend(1, uqcrq), form(1, first)])
    stabilize = cycle(rate=binding * first * uqcrb,
                      per_cycle=[spend(1, first), spend(1, uqcrb), form(1, helper),
                                 form(1, site), form(1, early)], publish_extent=True)
    finish = cycle(rate=completion * early * partners,
                   per_cycle=[spend(1, early), spend(1, partners), form(1, mature)],
                   publish_extent=True)


class FinalSubunit(Component):
    source = (
        "O14957, DOI 10.3389/fgene.2015.00134. UQCR11 joins late. "
        "Assume one per protomer and rapid dimer pairing. Only count "
        "stable completed capacity, ignoring any transient activity "
        "before addition. Borrow COMB joining slope at unit partner."
    )
    precursor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    joining = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=joining * precursor * subunit,
                     per_cycle=[spend(1, precursor), spend(1, subunit), form(1, product)],
                     publish_extent=True)


message = cell.stock(cytosol, "uqcr11_mrna", U)
engaged = cell.stock(cytosol, "uqcr11_ribosomes", U)
subunit = cell.stock(matrix, "inner_membrane_uqcr11", U)
late = cell.stock(matrix, "ciii_without_uqcr11", U)
free = cell.stock(matrix, "uqcc6_comb_sites", U)
cytb = cell.stock(matrix, "nascent_cytb", U)
bound = cell.stock(matrix, "comb_bound_cytb", U)
lost = cell.stock(matrix, "retired_cytb", U)
partners = cell.stock(matrix, "ciii_completion_sets", U)
ub = cell.stock(matrix, "inner_membrane_uqcrb", U)
uq = cell.stock(matrix, "inner_membrane_uqcrq", U)
early = cell.stock(matrix, "mt_cyb_uqcrb_uqcrq", U)
b_message = cell.stock(cytosol, "uqcrb_mrna", U)
b_engaged = cell.stock(cytosol, "uqcrb_ribosomes", U)
class LipidBinding(Component):
    """A helper has to hold phosphatidate before it can act."""

    source = (
        "PMID 25605331 reports phosphatidic acid binding by UQCC3; the "
        "affinity is not taken from it. Assumed 1/(U T) association and "
        "a 2 T stay, the scale this module uses for its own subunit "
        "captures. One lipid per helper, returned when the helper "
        "leaves COMC, so phosphatidate is conserved across the cycle."
    )
    bare: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    take = cycle(rate=binding * bare * lipid,
                 per_cycle=[move(1, bare, loaded), spend(1, lipid)], publish_extent=True)
    give = cycle(rate=off * loaded,
                 per_cycle=[move(1, loaded, bare), form(1, lipid)], publish_extent=True)


bare, helper, comc, loaded, first = (
    cell.stock(matrix, label, U) for label in (
        "lipid_free_uqcc3", "inner_membrane_uqcc3", "comc_cytb", "comc_cytb_two_heme_b",
        "comc_cytb_uqcrq",
    )
)
protection = CYTBProtection(helper=helper, comc=comc, heme=heme_b, loaded=loaded, first=first,
                            site=free, nascent=cytb, held=bound, retired=lost,
                            uqcrb=ub, uqcrq=uq, early=early, partners=partners, mature=late)
parts: tuple[Component, ...] = (
    protection,
    LipidBinding(bare=bare, lipid=pa, loaded=helper).named("l03_uqcc3_phosphatidate_binding"),
    Access(pool=bare).named("l03_lipid_free_uqcc3_access"),
    # Assume prompt import and insertion after cytosolic translation.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=subunit).named("translate_uqcr11"),
    tr.Translation(message=b_message, free=tr.free, engaged=b_engaged,
                   product=ub).named("translate_uqcrb"),
    FinalSubunit(precursor=late, subunit=subunit, product=unprocessed),
)
# One synthetic assembly pulse alongside the pre-existing mature pool.
# Site and completion stocks are initial cohorts without replacement.
start: dict[Stock, Quantity] = {free: 1 * U, cytb: 1 * U, bound: 0 * U, lost: 0 * U, partners: 1 * U,
                               message: 0 * U, engaged: 0 * U, subunit: 1 * U, late: 0 * U}
# Separate one free UQCR11 from each starting completion set. Omit
# it to trap one late equivalent per set used and compare quinol use.
# Split one B and Q per original completion set. Without B, COMB
# cannot reform and later CYB can be lost before capture.
start.update({ub: 1 * U, uq: 1 * U, early: 0 * U, b_message: 0 * U, b_engaged: 0 * U})
# Supply heme via FECH. Without this input the new assembly
# cohort waits before UQCRQ. Vary UQCC3 at fixed FECH and compare
# SDHD heme use. Each charge retains two hemes from loaded onward.
# Free helper plus comc + loaded + first stays fixed over this pulse.
# The helper now starts lipid free and loads from l03_crls1 phosphatidate,
# which itself starts empty there, so this cohort waits for lipid supply.
start.update({bare: 1 * U, helper: 0 * U, comc: 0 * U, loaded: 0 * U, first: 0 * U})

parts = (*parts, *shared_draws(helper))
