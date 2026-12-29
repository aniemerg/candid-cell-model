"""Compete for nuclear SAM at a subset of leaderless tRNA sites.

R03 Q8NBA8 GO:0016432 (IDA 549476, RHEA:62432) transfers the
aminocarboxypropyl group and produces methylthioadenosine (MTA).
Consequently SAM turnover now includes MTA as well as SAH. Row 549483
places isoform 2 in the nucleus. Human HEK293T tRNA mass spectrometry
and HeLa localization in doi:10.1038/s41467-019-13525-3 motivate one
eligible 20a site on a subset of the cohort and a nuclear DTWD2 pool.
The exact timing relative to tRNA processing is unresolved.

Assume one tenth of newly trimmed tRNAs can be modified. Count sites
within the existing cumulative leaderless inventory, which currently has
no exit. Each transfer removes one eligible site from further use.
Ignore protons and MTA salvage. At 1 U enzyme and starting donor of 4 U,
assume 1/T turnover per eligible site, comparable to leader removal,
with tenfold slower enzyme renewal. All scales are illustrative.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, function, parameter, reads_amount, spend
from runs.contributions import l07_kmt2a as donor, l07_pol3 as pol3
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


@function(units_of="eligible")
def vacant(eligible: Quantity, marked: Quantity) -> Quantity:
    return eligible - marked if eligible.value > marked.value else 0 * U


class AminocarboxypropylTransfer(Component):
    source = "Q8NBA8, RHEA:62432. Preserve tRNA and transfer once per eligible site."
    trimmed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    mta: Stock = reads_amount(U)
    fraction = parameter(0.1, within=(0, 1))
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * sam * vacant.of(fraction * trimmed, marked),
        per_cycle=[spend(1, sam), form(1, mta), form(1, marked)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_dtwd2_short", U)
mta = cell.stock(nucleus, "methylthioadenosine", U)
marked = cell.stock(nucleus, "trna_acp3u20a", U)
transferase = AminocarboxypropylTransfer(
    enzyme=active, sam=donor.sam, mta=mta, trimmed=pol3.trimmed, marked=marked,
)
parts: tuple[Component, ...] = (
    transferase,
    synthesis(active, 0.1 * U / T, source="Effective production and nuclear entry of DTWD2S."),
    degradation(active, 0.1 / T, source="Assume slow first-order loss of active DTWD2S."),
)
# Only products of the newly tracked tRNA cohort are counted.
start: dict[Stock, Quantity] = {active: 1 * U, mta: 0 * U, marked: 0 * U}
