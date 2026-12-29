"""BDNF-bound TrkB feeds MEK1 and ERK2-dependent synapsin marking.

OPM-P23560-P17600. PMID 8622996 supports Trk/MAPK signaling in
cerebrocortical neurons and reduced filament bundling by MAPK-marked
synapsin I. PMID 8702879 also finds three transfers and weaker bundling.
Lump the three sites without assigning human numbering. Assume ERK2
can supply this activity. Existing active ERK2 can act without BDNF.

Compare BDNF pulses at fixed responsive RAF, inactive MEK1 and SYN1.
Count two existing polymer equivalents per bundle and one synapsin.
Track unbundled actin available to Arp2/3. Each activated MEK1 and
marked SYN1 costs two and three ATP respectively. No vesicle flux
inferred. Short pulse before SYN1 dephosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l05_bdnf_s6 import occupied
from runs.contributions.l10_dusp7 import active, mek1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_pak5 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrkBundling(Component):
    source = (
        "Assume rapid adaptor and Ras coupling to a neuronal RAF subset. "
        "Borrow TrkB 0.5 U half-response and FGF19 relay transfer rates. "
        "Resolve only completed multisite products. Assume marked SYN1 "
        "cannot bundle, free SYN1 can pair two filament segments at unit "
        "input over 1 T with 2 T residence. Allow two free uses per T."
    )
    receptor: Stock = reads_amount(U)
    raf: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mek: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    syn: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(syn, capacity=limit * syn, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activate = cycle(rate=transfer * raf * precursor * atp * receptor / (0.5 * U + receptor),
                     per_cycle=[move(1, precursor, mek), move(2, atp, adp)], publish_extent=True)
    write = cycle(rate=transfer * erk * syn * atp,
                  per_cycle=[move(1, syn, marked), move(3, atp, adp)], publish_extent=True)
    pair = cycle(rate=capture * syn * actin * actin,
                 per_cycle=[move(1, syn, bundle), spend(2, actin)])
    release = cycle(rate=off * bundle, per_cycle=[move(1, bundle, syn), form(2, actin)])


raf, syn, marked, bundle = (
    cell.stock(cytosol, name, U) for name in (
        "trkb_responsive_raf", "mobile_syn1", "syn1_mapk_triphospho", "syn1_actb_bundle",
    )
)
parts: tuple[Component, ...] = (
    TrkBundling(receptor=occupied, raf=raf, precursor=substrate, mek=mek1, erk=active,
                syn=syn, marked=marked, actin=filament, bundle=bundle, atp=atp_c, adp=adp_c),
    synthesis(raf, 0 * U / T, source="Optional neuronal RAF pulse."),
    degradation(raf, 0.05 / T, source="Borrow active MEK1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (raf, syn, marked, bundle)}
