"""Human serum-accessible pulse, P35858 PMID 35907924 cryo-EM.

Compare receptor binding and IGFBP5 ternary occupancy at fixed
released IGF1 and total ALS. Count one IGF1 and one IGFBP3 per
complex. Both ternary species retain one shared ALS. Stop before
proteolysis. No conversion of liver copy number to serum supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_igfbp5 import als
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IgfThreeLoading(ProteoglycanRetention):
    source = "PMID 35907924. Assume IGF1 first at IGFBP5 1/(U T) binding and 0.25/T release."


class AlsLoading(SkaPairing):
    source = "Assume IGFBP5-like ALS recruitment at 1/(U T) with 2 T residence on loaded IGFBP3."


carrier, binary, ternary = (cell.stock(cytosol, name, U) for name in
    ("outside_igfbp3", "outside_igf1_igfbp3", "outside_igf1_igfbp3_als"))
parts: tuple[Component, ...] = (
    IgfThreeLoading(core=carrier, partner=released, bound=binary),
    AlsLoading(first=binary, second=als, pair=ternary),
    Access(pool=binary).named("igfbp3_loaded_access"),
    # Cathepsin G cleaves the ternary complex in l08b_ctsg_igf_release,
    # so it is drawn as well as formed. One policy, here.
    Access(pool=ternary).named("igf1_igfbp3_als_access"),
    Access(pool=als).named("outside_als_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, binary, ternary)}
