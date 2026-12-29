"""Q9H4D0. PMIDs 15037614, 19864413. Conditional neuronal membrane
cohort. Transfer Alc family ternary protection to CLSTN2 and choose
the ADAM10 route before PS1 cleavage. Cytosol indexes membrane faces
and associated lumenal products as in l09_bace1. Assume rapid mixing
of the selected trafficking cohort with endomembrane APP.

Compare AICD and released AlcICD with varying APBA2. Count protected
once in each partner. Shed equals stub plus occupied plus AlcICD.
Each occupied stub withholds one shared PS1 complex until cleavage.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_bace1 import AppProcessing, app, enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class X11Contact(BAF45Binding):
    source = (
        "Assume one APBA2 binds APP before one CLSTN2, each at "
        "1/(U T) with 2 T residence. Restrict shedding to unbound "
        "proteins. Protection of the binary complex is assumed."
    )


class AlcProcessing(AppProcessing):
    source = (
        "Transfer the APP processing scales to CLSTN2. Assume ADAM10 "
        "0.5/T turnover at saturation, half response 0.25 U. PS1 "
        "capture 1/(U T), release 1/T. One lumenal fragment set "
        "and one intracellular domain per stub. Buffered water."
    )


intact, adaptor, binary, protected, shed, stub, occupied, domain, peptides = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "membrane_clstn2", "available_apba2", "app_apba2", "app_apba2_clstn2",
        "lumenal_clstn2_ectodomain", "clstn2_ctf", "aph1a_clstn2_ctf",
        "cytosolic_clstn2_icd", "lumenal_clstn2_fragments",
    )
)
parts: tuple[Component, ...] = (
    X11Contact(scaffold=app, partner=adaptor, assembled=binary).named("apba2_app_contact"),
    X11Contact(scaffold=binary, partner=intact, assembled=protected).named("apba2_alc_contact"),
    Access(pool=binary).named("app_apba2_access"),
    Access(pool=intact).named("clstn2_access"),
    AlcProcessing(enzyme=adam10, substrate=intact, ectodomain=shed, stub=stub,
                  secretase=enzyme, bound=occupied, domain=domain, peptides=peptides),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
