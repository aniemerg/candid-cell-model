"""Transient versus retained cohesin in an optional STAG3-positive cohort.

CPX-6082 Description and Complex properties motivate a RAD21 closure
partner and a separate SMC1B/SMC3/STAG3 complement. Treat them as one
functional set each, preserving unknown multiplicities. PMID 25220052
reports transient DNA association of human cohesin ATPase mutants and
ATP-dependent stabilization. Borrow this distinction for the proposed
meiotic variant without inferring a meiotic residence time. This is distinct
from the existing post-replication STAG2 attachment cohort.

Supply 0.5 U partner sets with variable free RAD21. No new subunits over
the pulse. The preformed ATPase heads remain within the retained ring.
Count one effective ATP cost per stabilization, not individual hydrolyses.
Assume rapid nucleocytosolic exchange, buffered loader and a long-lived
retained state. Nucleotide competition reaches the common exchange pump.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class RAD21Retention(Component):
    source = (
        "CPX-6082, PMID 25220052. Assume receptor encounter and release on "
        "1 T scales at unit inputs and mean retention 10 T as for STAG2."
    )
    kleisin: Stock = reads_amount(U)
    heads: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    transient: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    stabilization = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.1 / T, nonnegative=True)
    engage = cycle(
        rate=encounter * kleisin * heads * vacant,
        per_cycle=[spend(1, kleisin), spend(1, heads), spend(1, vacant), form(1, transient)],
    )
    release = cycle(
        rate=dissociation * transient,
        per_cycle=[spend(1, transient), form(1, vacant), form(1, kleisin), form(1, heads)],
    )
    stabilize = cycle(
        rate=stabilization * transient * atp,
        per_cycle=[spend(1, transient), spend(1, atp), form(1, retained), form(1, adp), form(1, pi)],
        publish_extent=True,
    )
    unload = cycle(
        rate=loss * retained,
        per_cycle=[spend(1, retained), form(1, vacant), form(1, kleisin), form(1, heads)],
    )


rad21 = cell.stock(nucleus, "free_rad21", U)
heads = cell.stock(nucleus, "smc1b_smc3_stag3", U)
vacant = cell.stock(nucleus, "cohesin_vacancies", U)
transient = cell.stock(nucleus, "transient_rad21_stag3", U)
retained = cell.stock(nucleus, "retained_rad21_stag3", U)
start: dict[Stock, Quantity] = {
    rad21: 1 * U, heads: 0 * U, vacant: 1 * U, transient: 0 * U, retained: 0 * U,
}
retention = RAD21Retention(
    kleisin=rad21, heads=heads, vacant=vacant, transient=transient, retained=retained,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (RemodelerAccess(pool=transient).named("transient_rad21_access"), retention)
