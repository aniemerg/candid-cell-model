"""Q9NVN3. Select nascent GNAS Gs-alpha and GNAL Golf-alpha.
Competition is conditional on coexpression. Each translated chain
can be lost before capture or occupies one RIC8B until GTP-dependent
release. Follow GDP-bound Gs into beta-gamma assembly and Golf into
dopamine-responsive ADCY5. At matched translation vary one message
and compare available chaperone, guanine use and cAMP production.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l01_adcy5 as olf, l12_adrb2 as gs, translation as tr
from runs.contributions.l02_ric8a import GqMaturation, gtp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RicEightBMaturation(GqMaturation):
    source = (
        "Borrow RIC8A unit-stock capture and release without client "
        "ranking. Assume 1/T pre-signaling hydrolysis like the mature "
        "Gs and Golf cycles. Return one phosphate per GDP-loaded chain."
    )


free = cell.stock(cytosol, "free_ric8b", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("ric8b_client_access"),
    synthesis(free, 0.1 * U / T, source="Match RIC8A unit free availability."),
    degradation(free, 0.1 / T, source="Borrow RIC8A 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 1 * U}
for name, ready in (("gnas", gs.resting), ("gnal", olf.resting)):
    message, busy, chain, held, released = states = tuple(
        cell.stock(cytosol, name + "_" + key, U)
        for key in ("template", "translating", "unfolded", "ric8b", "new_gtp")
    )
    parts += (
        tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named(name + "_translation"),
        RicEightBMaturation(free=free, chain=chain, held=held, nucleotide=gtp, released=released,
                            ready=ready, pi=phosphate_c, reset=1 / T).named(name + "_folding"),
        Access(pool=chain).named(name + "_nascent_access"),
        degradation(chain, 0.5 / T, source="Borrow unprotected GNAQ 2 T lifetime."),
    )
    start.update({s: 0 * U for s in states})


# RIC8B (UniProt Q9NVN3, GO:0001965) supplies the cytosol pool read by RicEightBMaturation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RIC8B", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
