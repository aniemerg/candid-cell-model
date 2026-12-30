"""P62750, PMID 9687515 mammalian import assays. Select autonomous
KPNB1 transport of L23a among alternative receptors. Compete with RPL4
for carrier availability, without inferring identical contact sites.
One Ran-GTP returns with importin via the existing KPNA1 recycling path.

PMID 23636399 human large ribosomal subunit. Reassign a subset of uL15
particles awaiting eL19 to those also requiring uL23. The selected order
is illustrative. Include held in KPNB1 totals and count incorporated
RPL23A via the loading extent through subsequent ERI1 and pairing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l06_rpl4 as k, l06_rpl27a as large
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class DirectImport(Component):
    source = (
        "Assume 1:1 carrier capture and rapid nucleolar targeting upon "
        "Ran-mediated delivery. Borrow RPL4 unit encounter scale, "
        "buffer pore capacity. Only unbound cargo retires during transit."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * cargo * carrier,
                 per_cycle=[move(1, cargo, held), spend(1, carrier)])
    release = cycle(rate=capture * held * ran,
                    per_cycle=[move(1, held, imported), move(1, ran, returning)], publish_extent=True)


class Ul23Loading(Component):
    source = "Assume stable capture on the uL15 incorporation timescale."
    imported: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    load = cycle(rate=large.assembly.incorporation * imported * precursor,
                 per_cycle=[move(1, precursor, product), spend(1, imported)], publish_extent=True)


free = cell.stock(cytosol, "free_rpl23a", U)
held = cell.stock(cytosol, "kpnb1_rpl23a", U)
imported = cell.stock(nucleus, "nucleolar_rpl23a", U)
precursor = cell.stock(nucleus, "ul15_pre60s_lacking_ul23_el19", U)
parts: tuple[Component, ...] = (
    DirectImport(carrier=k.target, cargo=free, held=held, ran=k.ran_gtp,
                 returning=k.complexed, imported=imported).named("direct_rpl23a_import"),
    Ul23Loading(imported=imported, precursor=precursor, product=large.waiting),
    Access(pool=free).named("rpl23a_access"),
    synthesis(free, 0 * U / T, source="Optional uL23 pulse before import."),
    degradation(free, 0.2 / T, source="Borrow free uL15 loss without mapping total hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, imported, precursor)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl23a = measured_lifetime("RPL23A", free)
parts = life_rpl23a.renew(parts)
start.update(life_rpl23a.start)


# Human RPL23A (UniProtKB P62750, GO:0005737 cytoplasm, HDA, PMID 16791210) supplies
# DirectImport.
# Newly synthesized RPL23A can enter the nucleus by receptor-dependent import. Focus only on
# the soluble precursor that can be captured by an import receptor before nuclear entry. PMID
# 9687515 and 16791210.
# Stop at the cytosolic precursor. Nuclear entry still uses the existing receptor and Ran
# cycle. Assume one cytosolic maturation delay before use.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000198242, 2766.4 nCPM. The optional HEPATOCYTE
# setting uses this relative RNA input.
# Assume a mean translation time of 156/400 T from the UniProt chain length. Select RPL23A in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "RPL23A", life_rpl23a.arrival, location="cytosol", route="fold",
    resident=True, residues=156, ncpm=2766.4, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
