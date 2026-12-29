"""SACK1H/FAM83H. PMID 23902688 supports CK1 alpha recruitment
to epithelial keratin. PMID 27222304 links filament organization to
desmosomes and reports mouse epidermal localization. Transfer to a
conditional human basal keratinocyte, using contact capacity from
K5/K14 assembly. No specific phosphorylation target assumed.

Compare free CK1 alpha and periplakin occupancy at matched keratin
supply as SACK1H varies. Hypothesize local exclusion, without claiming
identical molecular epitopes. Each ternary reserves one keratin site,
one scaffold and one kinase. Packed keratin mass remains unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KeratinRecruitment(BAF45Binding):
    source = (
        "Assume one CK1 alpha per scaffold and one pair per "
        "keratin contact. Use 1/(U T) association and 2 T residence "
        "at both steps. Require release before kinase exchange."
    )


scaffold, kinase, pair, recruited = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_sack1h", "free_csnk1a1", "sack1h_ck1a", "keratin_sack1h_ck1a")
)
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U / T, source="Optional epithelial CK1 alpha supply."),
    degradation(kinase, 0.05 / T, source="Assume 20 T mean lifetime during free intervals."),
    Access(pool=kinase).named("csnk1a1_access"),
    Access(pool=pair).named("sack1h_pair_access"),
    KeratinRecruitment(scaffold=scaffold, partner=kinase, assembled=pair).named("sack1h_capture"),
    KeratinRecruitment(scaffold=pair, partner=accessible, assembled=recruited).named("sack1h_contact"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
