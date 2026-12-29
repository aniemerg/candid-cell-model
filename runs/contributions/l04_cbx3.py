"""R-HSA-427383 infers CBX3 recognition of H3K9me2 from mouse.
Compare optional HP1 gamma pulses on an equal nuclear H3K9me2
cohort. Assume the occupied tail is inaccessible to KDM3A and
SUV39H2 until release. Count it once as a tail and twice toward
methyl equivalents. Preserve both binding partners. The shared
tail pool lacks locus identity so no genome-wide transcription
effect is inferred from the rDNA association.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_kdm3a import me2
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l07_pbaf import RemodelerAccess


# Borrow illustrative reversible binding (2/(U T), 0.5/T) to allow
# exchange on the KDM3A timescale. One reader unit per exposed site.
reader = cell.stock(nucleus, "cbx3_free", U)
occupied = cell.stock(nucleus, "cbx3_h3k9me2", U)
# H3K9me2 reading here and the E2F6.com-1 assembly of l07_e2f6_com1, added
# for R-HSA-9007283, both request free CBX3. Its one allocation policy sits
# here with its declaration and start.
parts: tuple[Component, ...] = (
    CapPartner(cap=me2, partner=reader, occupied=occupied).named("cbx3_read_k9"),
    RemodelerAccess(pool=reader).named("cbx3_free_access"),
)
start: dict[Stock, Quantity] = {reader: 0 * U, occupied: 0 * U}
