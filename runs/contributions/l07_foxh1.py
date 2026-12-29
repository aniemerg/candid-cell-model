"""Conditional androgen response from free nuclear AR to FKBP51.

O75593 PMID 16120611 supports nuclear FOXH1 interaction and loss of
AR transcriptional foci. PMID 19433513 supports AR at intronic human
FKBP5 enhancers in prostate cell lines. For permissive prostate cells
assume one transiently masked AR chain per FOXH1 before dimerization.
This tests availability, without asserting direct FOXH1 occupancy at
FKBP5 or a measured gene-specific effect. Lump enhancer contacts into
one accessible slot and assume rapid export. Use only unmodified AR
during the pulse, with no inference about activity of modified forms.

At fixed eligible AR and FKBP5 slots vary nuclear FOXH1. Count two
AR per dimer or occupied locus, one in masked and each modified state.
Follow FKBP51 synthesis and HSP90 dimer availability for TSC2 folding.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_rnf6 import client
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ArPair(GmncDimer):
    source = "Assume 1/(U T) pairing and 2 T dwell as for GMNC, ligand retained."


class ArMask(BAF45Binding):
    source = "PMID 16120611. Match assumed AR pairing timescale at unit partner."


class FkbpSite(PromoterBinding):
    source = "PMID 19433513. Borrow accessible 1/(U T) recruitment and 2 T residence."


class FkbpOutput(MNTTemplate):
    source = "PMID 19433513. Assume one FKBP5 transcript per allocated Pol II completion."


class FkbpContact(BAF45Binding):
    source = (
        "doi:10.1038/s41594-023-01128-y. Borrow one FKBP51 per HSP90 "
        "dimer from human GR complex for a first encounter without "
        "explicit client. Assume mixed loading negligible and FKBP8 "
        "per-site rates 1/(U T), 0.5/T with two initial docking sites."
    )


fox, held, pair, site, occupied = nuclear = tuple(cell.stock(nucleus, s, U) for s in (
    "foxh1", "foxh1_ar", "ar_dimer", "fkbp5_enhancer", "fkbp5_ar_dimer",
))
message, inactive, busy, protein, complex_ = cyt = tuple(cell.stock(cytosol, s, U) for s in (
    "fkbp5_mrna", "fkbp5_inactive", "fkbp5_ribosomes", "fkbp51", "fkbp51_hsp90",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
parts: tuple[Component, ...] = (
    ArMask(scaffold=fox, partner=client, assembled=held),
    ArPair(chain=client, pair=pair),
    RemodelerAccess(pool=pair).named("ar_dimer_access"),
    FkbpSite(free=pair, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    FkbpOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("fkbp5_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("translate_fkbp5"),
    FkbpContact(scaffold=empty, partner=protein, assembled=complex_, association=2 / (U * T)),
    RemodelerAccess(pool=protein).named("fkbp51_access"),
    degradation(protein, 0.1 / T, source="Illustrative 10 T free cochaperone lifetime."),
)
