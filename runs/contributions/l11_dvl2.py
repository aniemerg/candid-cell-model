"""At permissive Wnt and fixed FZD4 vary DVL2 supply. Follow
alternative DVL3 recruitment and DNER capture. Count all three new
states in FZD4 and DVL2 totals. Only selected retains AP2, EPN3,
lipid and clathrin. Internal DVL2 remains receptor-associated over
the initial pulse. Return AP2 before clathrin uncoating.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_dvl2 import free
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_fzd6 import Fzd6Recruitment
from runs.contributions.l09_pdzrn3 import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dner import DnerSorting
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free as ap2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FrizzledContact(Fzd6Recruitment):
    source = (
        "O14641 PMID 17199046 DVL2 recruitment in activated FZD4 "
        "uptake. Borrow FZD6 1 T unit encounter and 2 T residence "
        "and assume exclusive access with DVL3. Hepatocyte 11400 "
        "copies/cell (PMID 35579278 EV2 Tab3 row 2098) does not "
        "determine the neuronal DVL2 fraction or U."
    )


class FrizzledScission(DnerSorting):
    source = (
        "PMID 17199046 AP2 mu2 engagement through DVL2. Select a "
        "neuronal DNM1-positive cohort with permissive EPN3. Borrow "
        "DNER kinetics and one effective GTP hydrolysis per occupied "
        "pit. Buffer water. No PDZRN3-dependent tag on this route."
    )


paired, selected, internal = (
    cell.stock(cytosol, name, U) for name in (
        "pcp_fzd4_dvl2", "ap2_epn3_fzd4_dvl2", "internal_fzd4_dvl2",
    )
)
parts: tuple[Component, ...] = (
    FrizzledContact(inhibitor=surface, partner=free, bound=paired),
    Access(pool=paired).named("pcp_fzd4_dvl2_access"),
    Access(pool=selected).named("ap2_fzd4_access"),
    FrizzledScission(receptor=paired, site=competent, bound=selected, early=internal, adaptor=ap2,
                      coat=detached, dynamin=active, donor=gtp, spent=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (paired, selected, internal)}
