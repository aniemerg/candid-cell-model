"""R-HSA-5696958. PMID 17443180 shows human CDC20 editing by
USP44 and stabilization of MAD2 association. Use the specific
checkpoint copy still complexed with MAD2 after ANAPC15 release.
Compete with p31 for this pair. Return intact MAD2:CDC20 to the
checkpoint pool, where available BUBR1:BUB3 can recapture it.
Leave APC-bound coactivator and displaced CDC20 separate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l08_mad2l1 import pair as recovered
from runs.contributions.l09_anapc15 import pair as tagged
from runs.contributions.l09_uchl3 import Deconjugation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cdc20Rescue(Deconjugation):
    source = (
        "Assume complete chain removal with buffered water at 1/(U T) "
        "to match ANAPC15 unit commitment. Keep the detached package "
        "separate from activated donors. No rescue after opening."
    )


active = cell.stock(cytosol, "mitotic_active_usp44", U)
released = cell.stock(cytosol, "usp44_detached_packages", U)
parts: tuple[Component, ...] = (
    Access(pool=tagged).named("mad2_tagged_cdc20_access"),
    Cdc20Rescue(enzyme=active, adduct=tagged, peptide=recovered, free=released),
    synthesis(active, 0 * U / T, source="Optional post-envelope-breakdown cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T CDC20-APC lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, released: 0 * U}


# USP44 (UniProt Q9H0E7) supplies the cytosol pool read by Cdc20Rescue.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "USP44", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
