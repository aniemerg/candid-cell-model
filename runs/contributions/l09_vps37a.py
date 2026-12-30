"""Q8NEZ2. PMIDs 24284069, 22405001 support preferential
UBAP1 incorporation with VPS37A in endosomal ESCRT-I. Resolve
the optional l09_vps28 matched inventory into free inputs. No
inference that a pair exists independently in vivo. Follow the
VPS28 split with MVB12A at fixed free TSG101 and the resulting
l11_ubap1 cargo transfer to ESCRT-II. Count one of each input
through committed trio, tetramer and bound complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps28 import a
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Vps37Selection(InhibitorBinding):
    source = (
        "Assume reversible 1:1 matching with ESCRT-I encounter "
        "1/(U T) and release 0.25/T until VPS28 commitment. "
        "Exclude alternative VPS37 isoforms in this cohort."
    )


vps37a = cell.stock(cytosol, "unpaired_vps37a", U)
ubap1 = cell.stock(cytosol, "unpaired_ubap1", U)
parts: tuple[Component, ...] = (
    Vps37Selection(inhibitor=vps37a, partner=ubap1, bound=a, release=0.25 / T),
    Access(pool=a).named("vps37a_ubap1_access"),
    Access(pool=vps37a).named("vps37a_access"),
    Access(pool=ubap1).named("unpaired_ubap1_access"),
    *(synthesis(s, 0 * U / T, source="Optional subunit pulse as for VPS28.") for s in (vps37a, ubap1)),
    *(degradation(s, 0.05 / T, source="Assume 20 T free lifetime, five pairing residences.")
      for s in (vps37a, ubap1)),
)
start: dict[Stock, Quantity] = {vps37a: 0 * U, ubap1: 0 * U}


# UBAP1 (UniProt Q9NZ09, GO:0043130) supplies the cytosol pool read by Vps37Selection.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UBAP1", ubap1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
