"""UPB-Q01968-Q8N4B1. PHETA1 holds OCRL on sorting endosomes.

PMID 20133602 (Swan et al. 2010, PNAS; Ses1 is PHETA1): a short F&H
motif binds the ASH-RhoGAP-like domain of OCRL, the site APPL1 uses,
and the two partners exclude each other. PMID 21666675 gives the
structure of that contact. PMID 21233288 (Noakes et al. 2011, Mol
Biol Cell; IPIP27A is PHETA1, cultured cells): the IPIP27 proteins sit
on early and recycling endosomes and the TGN and are needed for
receptor return to the TGN and to the surface. None of the three
abstracts gives a cellular rate, and peptide affinities from the
structural work are not transferred to full-length proteins here.

One free endosomal PHETA1 (l08_plekhj1 partner) binds one exchangeable
active OCRL (l11_pip4k2b ocrl) reversibly. The contact leaves the
5-phosphatase domain free, so held OCRL stays catalytic. It works on
the early endosomal PI(4,5)P2 that arrives on Rab5 carriers
(l11_inpp5f residual to internal, one phosphate released), next to
free OCRL acting there. Held OCRL is not available to Rab6 capture at
the Golgi (l11_golgi_ocrl) or to late endosomal PI(4,5)P2 clearance
(l11_pip4k2b), so PHETA1 moves OCRL activity toward the sorting
endosome. Held PHETA1 cannot bind PLEKHJ1 and still sorts receptor
(l08_plekhj1). APPL1 is not in the cell, so its competition is absent.

Assumed: 1:1 counting although IPIP27 proteins dimerize, exclusion of
PLEKHJ1 from OCRL-bound PHETA1, no Rab5 carrier requirement for the
anchored enzyme, and no loss of either protein while paired (existing
first-order losses act on the free forms only, so pairing lengthens
OCRL residence). Count the pair once toward PHETA1 and once toward OCRL.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_inpp5b_rab8 import RecruitedFivePhosphatase
from runs.contributions.l08_plekhj1 import engaged, partner
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp5f import internal, residual
from runs.contributions.l11_pip4k2b import ocrl


class MotifPairing(Component):
    source = (
        "PMID 20133602 F&H motif contact. Rates assumed: borrow the "
        "1/(U T) encounter at unit partners that l08_plekhj1 uses for "
        "PHETA1 and the 2 T residence of Rab6-bound OCRL in "
        "l11_golgi_ocrl. Neither is a measured cellular rate."
    )
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * adaptor * enzyme,
                 per_cycle=[spend(1, adaptor), spend(1, enzyme), form(1, pair)],
                 publish_extent=True)
    release = cycle(rate=dissociation * pair,
                    per_cycle=[spend(1, pair), form(1, adaptor), form(1, enzyme)])


class AnchoredOcrl(RecruitedFivePhosphatase):
    source = (
        "RHEA:22764 for OCRL, PMID 7761412. Borrow the recruited "
        "5-phosphatase activity of 1/(U T) used for Golgi-bound OCRL. "
        "Enzyme is retained. One PI(4,5)P2 gives one PI4P and one "
        "phosphate. Water buffered."
    )


parts: tuple[Component, ...] = (
    MotifPairing(adaptor=partner, enzyme=ocrl, pair=engaged).named("l01b_pheta1_ocrl_pairing"),
    AnchoredOcrl(localized=engaged, substrate=residual, product=internal,
                 pi=phosphate_c).named("l01b_pheta1_ocrl_hydrolysis"),
)
# Compare early and late endosomal PI4P, Rab6-bound OCRL and returned
# receptor across PHETA1 supply at matched OCRL. Implemented and
# parse-checked only. The paired stock and its start are in l08_plekhj1.
start: dict[Stock, Quantity] = {}
