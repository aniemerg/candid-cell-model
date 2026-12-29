"""Resolve initial Spindly capture for a subset of mitotic sites.

Q96EA4, PMID 19468067 supports dynactin recruitment and PMID 28320825
shows farnesyl-dependent docking to human RZZ. Subtract the optional
RZZ-positive, Spindly-limited input from l01_knl.sites in a matched
comparison. Those original sites retain their implicit adaptor supply.
Use preprocessed SPDL1 units and one effective RZZ site per module.

Add empty and primed to the MIS12 balance. Follow shared dynactin
through corona and KMN assembly. Upon handoff mark each SPDL1 set as
committed for the rest of the pulse. This records unavailable adaptor
without implying dissociation before stripping. Count free, primed
and committed together. Compare BICD2 access at equal dynactin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_knl import corona
from runs.contributions.l11_dynactin import dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindlyLoading(Component):
    source = (
        "Assume dynein available. Borrow 1 T unit encounter and loading "
        "from CoronaLoading, 2 T residence before commitment and 2/T "
        "primed access. CoronaLoading owns shared dynactin allocation."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(primed, capacity=limit * primed, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * site * free, per_cycle=[move(1, site, primed), spend(1, free)])
    release = cycle(rate=off * primed, per_cycle=[move(1, primed, site), form(1, free)])
    recruit = cycle(rate=loading * primed * scaffold,
                    per_cycle=[move(1, primed, loaded), spend(1, scaffold), form(1, committed)],
                    publish_extent=True)


empty, free, primed, committed = (
    cell.stock(cytosol, name, U) for name in (
        "mis12_rzz_vacant", "farnesyl_spdl1_sets", "mis12_rzz_spdl1", "committed_spdl1_sets",
    )
)
parts: tuple[Component, ...] = (
    SpindlyLoading(site=empty, free=free, primed=primed, scaffold=dynactin,
                   loaded=corona, committed=committed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (empty, free, primed, committed)}
