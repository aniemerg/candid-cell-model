"""Q99748. Hold GDNF fixed and supply mature extracellular
neurturin dimers in a neuronal pulse. Compare free RET, GDNF
complexes available for DOK6 and shared MEK1 activation. Each
complete complex retains two RET, two GFR-alpha2 and a ligand
dimer, with two ATP to ADP upon activation. Binding alone
produces no RAF signal. No survival endpoint inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_gdnf as ref
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurturinRelay(ref.RetRelay):
    source = (
        "PMC6669014 reconstituted human NRTN:GFR-alpha2:RET "
        "heterohexamer. Assume stable assemblies during the pulse, "
        "borrow GDNF cooperative capture 1/(U² T) and representative "
        "Y1062 activation 0.5/(U T). Extrapolate the GDNF RAF relay "
        "at low combined receptor occupancy relative to its 0.5 U "
        "midpoint. No affinity difference assigned."
    )


ligand, coreceptor, loaded, assembled, signaling = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_nrtn_dimer", "surface_gfra2", "nrtn_two_gfra2",
    "nrtn_gfra2_ret", "nrtn_gfra2_ret_two_py1062",
))
parts: tuple[Component, ...] = (
    Access(pool=ref.ret).named("free_surface_ret_access"),
    NeurturinRelay(ligand=ligand, coreceptor=coreceptor, ret=ref.ret, loaded=loaded,
                   assembled=assembled, signaling=signaling, raf=ref.raf,
                   inactive=ref.substrate, active=ref.mek1, atp=ref.atp_c, adp=ref.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
