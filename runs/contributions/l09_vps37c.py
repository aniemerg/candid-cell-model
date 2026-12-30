"""PMID 24284069. Mammalian selective ESCRT-I assembly supports
MVB12A with VPS37B or C. Complement the earlier precommitted B
input with unallocated partners. Keep distinct C complexes to count
one VPS37C through each stage. Follow competition for TSG101 and
delivery by the separate UBAP1 route. No cargo preference assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_mvb12a import MvbAssembly, client
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps28 import Vps28Commitment, vps28, b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VariantChoice(Vps28Commitment):
    source = (
        "Assume equal 1 T capture at 1 U available partner. Count "
        "one VPS37 and one MVB12A per committed pair, with subsequent "
        "VPS28 and TSG101 recruitment as for the prepaired B input."
    )


class CAssembly(MvbAssembly):
    source = (
        "Replace VPS37B by VPS37C in the 1:1:1:1 tetramer. Assume "
        "the same TSG101 encounter at 1/(U T) and 4 T residence."
    )


mvb, free_b, free_c, c, trio, assembled = (
    cell.stock(cytosol, name, U) for name in (
        "available_mvb12a", "available_vps37b", "available_vps37c",
        "vps37c_mvb12a_sets", "mvb12a_vps28_vps37c", "mvb12a_vps37c_escrt_i",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=mvb).named("mvb12a_access"),
    VariantChoice(core=mvb, adaptor=free_b, active=b).named("mvb12a_vps37b"),
    VariantChoice(core=mvb, adaptor=free_c, active=c).named("mvb12a_vps37c"),
    Vps28Commitment(core=vps28, adaptor=c, active=trio).named("vps28_vps37c"),
    CAssembly(tsg=client, partners=trio, assembled=assembled),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mvb, free_b, free_c, c, trio, assembled)}

parts = (*parts, *shared_draws(free_c))
