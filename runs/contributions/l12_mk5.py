"""Q8IW41, PMID 19166925. In the PKA-responsive comparison
MK5 phosphorylates HSP27 at Ser78 and Ser82. Resolve Ser82 alone.
PMID 8226968 links human HSP27 phosphorylation to microfilament
dynamics in hamster cells. Test reversible monomer retention by
unmodified HSP27 as a limiting hypothesis for the observed direction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActinBuffer(Component):
    source = (
        "Assume one accessible HSPB1 site per ACTB, occupancy excludes "
        "phosphorylation, and marked sites have negligible binding over "
        "this pulse. Ignore dephosphorylation and buffer protons. Set "
        "unit-input capture, release and marking hazards to 1/T for "
        "equal competition with a two-pool/T allocation limit."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * site * monomer,
                 per_cycle=[move(1, site, complexed), spend(1, monomer)])
    release = cycle(rate=off * complexed, per_cycle=[move(1, complexed, site), form(1, monomer)])
    modify = cycle(rate=transfer * kinase * site * atp,
                   per_cycle=[move(1, site, marked), move(1, atp, adp)], publish_extent=True)


mk5, site, marked, bound = (
    cell.stock(cytosol, name, U) for name in (
        "active_mapkapk5", "free_hspb1", "hspb1_pser82", "hspb1_actb",
    )
)
buffer = ActinBuffer(kinase=mk5, site=site, marked=marked, monomer=actb_protein,
                     complexed=bound, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    buffer,
    synthesis(mk5, 0 * U / T, source="Optional active cytosolic kinase pulse."),
    degradation(mk5, 0.1 / T, source="Assume 10 T active residence including inactivation."),
)
# Count bound with ACTB. Site + marked + bound is conserved.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mk5, site, marked, bound)}
