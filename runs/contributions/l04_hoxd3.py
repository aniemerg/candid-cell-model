"""R-HSA-5617652 supports HOXD3 translation. Use a separate
endothelial comparison motivated by PMID 14610084, HOXD3 regulation
of integrin alpha5 expression. Model a small ITGA5 promoter share
(e.g. 0.01 U) only in that context. Assume rapid nuclear entry and
one effective HOXD3 unit per occupied site. No integrin assembly or
vessel behavior inferred.

At matched HOXD3 input vary shared ribosome demand for available
HOXD3 and exported reporter RNA. Each translation restores one
ribosome. Bound sites protect their factor. One TAP pair per cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_mnt as reporter, l04_adar2 as export, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Alpha5Template(reporter.MNTTemplate):
    source = "Borrow MNT Pol II completion weighting for occupied ITGA5 sites."


message, inactive, busy, output, retired = (
    cell.stock(cytosol, name, U) for name in (
        "hoxd3_message", "hoxd3_inactive", "hoxd3_ribosomes", "itga5_reporter", "itga5_reporter_inactive",
    )
)
protein, site, bound, nuclear, loaded = (
    cell.stock(nucleus, name, U) for name in (
        "available_hoxd3", "itga5_promoter", "itga5_hoxd3", "itga5_reporter_nuclear", "tap_itga5_reporter",
    )
)
parts: tuple[Component, ...] = (
    # Match HOXB2 synthesis and decay rates, 1 T capture and 2 T residence.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxd3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("translate_hoxd3"),
    degradation(protein, 0.05 / T, source="Assume 20 T free lifetime."),
    Access(pool=protein).named("hoxd3_access"),
    CapPartner(cap=site, partner=protein, occupied=bound, association=1 / (U * T)).named("itga5_capture"),
    Alpha5Template(productive=reporter.ac.productive, actb=reporter.tx.actb_available,
                   aldh2=reporter.tx.aldh2_available, available=bound, message=nuclear),
    export.HostDelivery(nuclear=nuclear, receptor=export.tap.pair, loaded=loaded,
                        message=output).named("itga5_reporter_export"),
    tr.MessageDecay(message=output, inactive=retired).named("itga5_reporter_decay"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    message, inactive, busy, output, retired, protein, site, bound, nuclear, loaded,
)}
