"""UPB-Q01968-Q6ICB4. PHETA2 is a second endosomal anchor for OCRL.

PMID 20133602 (Swan et al. 2010, PNAS): two closely related endocytic
proteins, Ses1 (PHETA1) and Ses2 (PHETA2), share the F&H motif that
binds the ASH-RhoGAP-like domain of OCRL at the site APPL1 uses.
PMID 21233288 (Noakes et al. 2011, Mol Biol Cell; cultured cells;
IPIP27B is PHETA2): both IPIP27 proteins sit on early and recycling
endosomes and the TGN and are needed for receptor return. No cellular
rate is given, and peptide affinities are not transferred.

One free endosomal PHETA2 binds one exchangeable active OCRL with the
law l01b_pheta1_ocrl uses for PHETA1. The 5-phosphatase domain stays
free, so held OCRL hydrolyzes early endosomal PI(4,5)P2 (l11_inpp5f).
PHETA2 therefore competes with PHETA1, Rab6 capture at the Golgi and
late endosomal clearance for the same OCRL, and moves 5-phosphatase
activity toward the sorting endosome when PHETA1 is scarce. PHETA2
starts at zero with optional supply, so nothing changes by default.

Assumed: the same rates as PHETA1, 1:1 counting, no PLEKHJ1 contact
for PHETA2, and no loss of either protein while paired. The share of
receptor return that PHETA2 carries (l08_plekhj1 reads PHETA1 only)
is unknown here, not zero. Count the pair once toward PHETA2 and
once toward OCRL.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01b_pheta1_ocrl import AnchoredOcrl, MotifPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp5f import internal, residual
from runs.contributions.l11_pip4k2b import ocrl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecondMotifPairing(MotifPairing):
    source = (
        "PMID 20133602, shared F&H motif. Rates assumed equal to the "
        "PHETA1 pairing: 1/(U T) encounter at unit partners and 2 T "
        "residence."
    )


class SecondAnchoredOcrl(AnchoredOcrl):
    source = (
        "RHEA:22764 for OCRL. Same recruited 5-phosphatase activity "
        "of 1/(U T) as PHETA1-held OCRL. Enzyme is retained. One "
        "PI(4,5)P2 gives one PI4P and one phosphate. Water buffered."
    )


adaptor = cell.stock(cytosol, "endosomal_pheta2", U)
pair = cell.stock(cytosol, "endosomal_pheta2_ocrl", U)
parts: tuple[Component, ...] = (
    SecondMotifPairing(adaptor=adaptor, enzyme=ocrl, pair=pair).named("l01b_pheta2_ocrl_pairing"),
    SecondAnchoredOcrl(localized=pair, substrate=residual, product=internal,
                       pi=phosphate_c).named("l01b_pheta2_ocrl_hydrolysis"),
    Access(pool=adaptor).named("l01b_endosomal_pheta2_access"),
    synthesis(adaptor, 0 * U / T, source="Optional endosomal PHETA2 supply."),
    degradation(adaptor, 0.05 / T, source="Borrow the 20 T free lifetime l11_pip4k2b uses for OCRL."),
)
# Compare PHETA1-held OCRL, Rab6-bound OCRL and early endosomal PI4P
# across PHETA2 at matched OCRL. Implemented and parse-checked only.
start: dict[Stock, Quantity] = {adaptor: 0 * U, pair: 0 * U}
