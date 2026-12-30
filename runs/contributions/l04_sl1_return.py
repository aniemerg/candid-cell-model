"""R-HSA-73739. PMC4449194 supports CDC14B reversal of TAF1C
phosphorylation at mitotic exit. PMID 11250901 supports PCAF
acetylation of TAF1B and enhanced promoter binding. Assume exit
cohorts retain a matched phospho-UBTF site as in l05_ubtf, with
SL1 able to rejoin it after T852 reset and restoration of both
acetyls. Treat nuclear KAT2B-SAGA as the available PCAF fraction.
No requirement for this order outside the conditional cohort.

Compare equal mitotic cohorts with and without PCAF for RRN3
recruitment and acetyl-CoA available for histone writing.
One site accompanies each SL1 through all states. Release one
phosphate per CDC14B reset and one CoA per acetyl restored.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions import l04_taf1b as prior, l07_pcaf as writer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ExitReset(Component):
    source = "Borrow CDC14A 1/(U T) rate on IRP2, water and phosphate exchange buffered."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    erase = cycle(rate=activity * enzyme * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


class RestoreAcetyl(Component):
    source = "Borrow PCAF 0.3/(U² T) rate for either site."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(rate=activity * enzyme * substrate * donor,
                  per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


class RejoinUBTF(Component):
    source = "Assume 1 T for matched phospho-UBTF and acetylated SL1 to rejoin."
    eligible: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    delay_rate = parameter(1 / T, nonnegative=True)
    recruit = flow(source=eligible, target=ready, rate=delay_rate * eligible, publish_total=True)


active = cell.stock(nucleus, "active_cdc14b", U)
plain, mono, double = (cell.stock(nucleus, "ubtf_matched_sl1_ac" + str(i), U) for i in range(3))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional mitotic exit pulse."),
    degradation(active, 0.02 / T, source="Match CDC14A lifetime of 50 T."),
    Access(pool=prior.double).named("sl1_ac2_exit_access"),
    Access(pool=prior.single).named("sl1_ac1_exit_access"),
    *(ExitReset(enzyme=active, marked=before, plain=after, pi=phosphate_c).named("sl1_exit_" + str(i))
      for i, (before, after) in enumerate(((prior.repressed, plain), (prior.single, mono), (prior.double, double)))),
    *(RestoreAcetyl(enzyme=writer.pcaf, substrate=before, product=after,
                    donor=writer.s.acetyl_coa, spent=writer.s.coa).named(name)
      for name, before, after in (("sl1_ac_first", plain, mono), ("sl1_ac_second", mono, double))),
    RejoinUBTF(eligible=double, ready=prior.pol.sl1_ready),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, plain, mono, double)}


# CDC14B (UniProt O60729, RHEA:10684) supplies the nucleus pool read by ExitReset.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CDC14B", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
