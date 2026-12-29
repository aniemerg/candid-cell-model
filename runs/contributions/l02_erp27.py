"""Q96DN0 ERP27. A lectin-independent way to bring ERp57 to a client.

PMID 16940051 (human, recombinant and cell work): ERp27 is a
non-catalytic PDI-family protein of the ER lumen that binds an
unfolded peptide and binds ERp57 (PDIA3) at the site calreticulin
uses. PMID 23192347 (structure and binding): the b domain holds
unfolded substrate, and expression rises with ER stress. No affinity
for ERp57 is mapped to U. The stress annotation itself is IBA.

Physical step under ER stress: ERp27 holds one exposed client from
the shared ER cohort that BiP, DNAJC3 and ERdj3 work on, then
recruits one free ERp57 from l02_pdia3 without needing a
monoglucosylated glycan. One effective isomerization releases all
three. The second mechanism is ERp57 supply. Each ternary state
holds an ERp57 that calnexin and calreticulin would otherwise use
on Glc1Man9 clients, so induced ERp27 slows that lectin route while
it keeps its own clients out of the UGGT2 and BiP pools.

The client returns to the same open pool with no claim of folding
success and no net disulfide change. ERp27 arrival is conditional
at zero, standing for stress induction. Count ERp57 across free,
both lectin ternaries and this one.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_pdia3 import LectinIsomerization, active as pdia3
from runs.contributions.l05_ficd import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Erp27Hold(SkaPairing):
    source = (
        "Assumed. One client per ERp27, unit encounter and 2 T "
        "residence, the generic ER hold scale. Glycan independent."
    )


class Erp27Isomerization(LectinIsomerization):
    source = (
        "Borrow the calreticulin P-domain numbers of l02_pdia3, "
        "1/(U T) encounter, 0.9/T escape and 1 T productive "
        "residence, because ERp27 uses the same ERp57 site (PMID "
        "16940051). Its own affinity is not set here. Completion "
        "frees ERp27, ERp57 and the client together."
    )


erp27, held, ternary = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_available_erp27", "er_erp27_uggt2_client", "er_erp27_client_pdia3",
))
parts: tuple[Component, ...] = (
    Access(pool=erp27).named("l02_erp27_access"),
    Access(pool=held).named("l02_erp27_client_access"),
    Access(pool=ternary).named("l02_erp27_pdia3_access"),
    Erp27Hold(first=client, second=erp27, pair=held).named("l02_erp27_client_hold"),
    Erp27Isomerization(lectin=erp27, client=held, enzyme=pdia3, ternary=ternary,
                       released=client).named("l02_erp27_pdia3_isomerization"),
    synthesis(erp27, 0 * U / T, source="Conditional ER-stress induction of ERp27."),
    degradation(erp27, 0.05 / T, source="Borrow the 20 T free lifetime used for ERp57."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
