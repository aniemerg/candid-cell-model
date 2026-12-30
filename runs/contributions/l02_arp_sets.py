"""Optional assembly cohort for CPX-2592 and CPX-2579.

R03 Identifiers: one each of O15144, O15145, P59998, P61158, P61160
per shared set. Pair Q92747/Q9BPX5 or O15143/O15511 to complete it.
Sets are accounting units, not asserted intermediates. Restrict the
cohort to two specified combinations. Assume irreversible completion
over this interval at 1/(U T) for either pair. No supplies by default.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp, l01_priming as prime, l10_exchange as energy
from runs.contributions.destinations import filament
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ArpPartition(Component):
    source = "CPX-2579 and CPX-2592 rosters. Competing assembly consumes one common set per complex."
    common: Stock = reads_amount(U)
    pair_a: Stock = reads_amount(U)
    pair_b: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    rate_a = parameter(1 / (U * T), nonnegative=True)
    rate_b = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=rate_a * common * pair_a,
                  per_cycle=[spend(1, common), spend(1, pair_a), form(1, a)])
    second = cycle(rate=rate_b * common * pair_b,
                   per_cycle=[spend(1, common), spend(1, pair_b), form(1, b)])


class VariantGrowth(Component):
    source = (
        "Abella et al. doi:10.1038/ncb3286 Figs 3-4, isoform assembly "
        "and stability comparisons. Do not assign a ranking to these mixed "
        "pairs from the B/5L versus A/5 comparison. Borrow l01_arp side "
        "binding and 0.5/(U T) addition as parity assumptions. Branch sites "
        "are unresolved, competition acts through shared sets, ATP and ACTB."
    )
    recruited: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    addition = flow(source=monomer, target=polymer, rate=elongation * recruited * monomer,
                    publish_total=True)


common = cell.stock(cytosol, "arp_common_five", U)
pair_a = cell.stock(cytosol, "arpc1a_5l_sets", U)
pair_b = cell.stock(cytosol, "arpc1b_5_sets", U)
latent = cell.stock(cytosol, "cpx2579_unprimed", U)
free = cell.stock(cytosol, "cpx2579_free", U)
bound = cell.stock(cytosol, "cpx2579_filament_bound", U)
assembly = ArpPartition(common=common, pair_a=pair_a, pair_b=pair_b, a=prime.latent, b=latent)
priming = prime.ArpPriming(latent=latent, competent=free, atp=energy.atp_c,
                           adp=energy.adp_c).named("prime_2579")
binding = arp.SideBinding(polymer=filament, available=free, recruited=bound).named("bind_2579")
growth = VariantGrowth(recruited=bound, monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (assembly, priming, binding, growth)
start: dict[Stock, Quantity] = {s: 0 * U for s in (common, pair_a, pair_b, latent, free, bound)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=pair_b).named("bl_l02_arp_sets_pair_b_access"),
)
