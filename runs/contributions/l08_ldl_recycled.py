"""R-HSA-171122 for the standing receptor. Recycled surface LDLR
binds native LDL and carries it in.

l02_galnt11 binds LDL only on a receptor's first, glycan-resolved
pass, and l08_ldlr moves the recycled surface receptor in and out
with no particle on it. TMEM97 and LRP6 add assisted routes. The
plain event, one apoB-100 particle on one recycled receptor, was
missing, so a receptor that had returned to the surface delivered
nothing on its later rounds.

PMID 2722848 (solubilized human receptor, solid phase): LDL binds
one particle per receptor with the same high affinity at 4 and 37 C
and comes off in acid. PMID 6263497 (human fibroblasts): a receptor
brings in about 100 particles per 20 h, so it is reused many times,
and with monensin blocking return about 75% of surface receptors
were gone in 15 min with LDL present against about 50% trapped in
the same time, which the abstract leaves unclear and is read here
as the condition without LDL. PMID 221835 reviews entry through
coated pits.

Free recycled receptor and outside LDL form a surface pair that
either parts again or enters. Entry reads the same DAB2 pit
adaptor as the empty receptor in l08_ldlr and runs at twice its
hazard. Acid release is lumped into entry as in l02_galnt11: the
particle joins endosomal native LDL and the receptor joins the
recycling pool that Commander returns.

Limiting partner: free surface LDLR, which PCSK9 diversion, MYLIP,
remnants, the lipase bridge, TMEM97 and LRP6 also draw, and behind
it Commander-limited return. Seen elsewhere: outside LDL falls for
LSR, biglycan and first-pass receptors, endosomal LDL rises for the
lysosomal routes, and occupied receptor is out of reach of PCSK9
at the surface. At fixed outside LDL vary Commander or PCSK9 and
compare delivered particles.

Counts: receptor is free + this pair + recycling beside its other
states. A particle is outside, on this pair or delivered.

Measured: 1:1 binding, reuse and faster removal with LDL. The ratio
of 2 is ln 4 over ln 2 from the two 15 min fractions. Borrowed: the
1/(U T) encounter and 2 T residence of the sialylated receptor in
l02_galnt11, and the l08_ldlr entry law and scales. Assumed: no
PCSK9 encounter while occupied. Twelve minutes per round trip has
no minutes to T mapping and sets nothing. Hepatocyte APOB copies
(PMID 35579278 EV2 Tab3 row 3100, 3.3e5) do not measure outside
particles. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_galnt11 import delivered, ldl
from runs.contributions.l08_ldlr import internal, surface
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecycledReceptorLoad(Component):
    source = (
        "P01130 with P04114. PMID 2722848 for one particle per "
        "receptor, PMID 6263497 for reuse and the twofold faster "
        "removal of occupied receptor. Borrowed: 1/(U T) binding and "
        "0.5/T release from l02_galnt11, and the 1/T uptake, half "
        "basal and half adaptor-read at 1 U pit adaptor, of "
        "l08_ldlr. The adaptor is read and not consumed, as there. "
        "Receptor and outside LDL policies stay with their owners."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    pit_scale = parameter(1 / U, nonnegative=True)
    occupied_gain = parameter(2, nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, receptor), form(1, ligand)])
    enter = cycle(rate=occupied_gain * uptake * bound * (1 + pit_scale * adaptor) / 2,
                  per_cycle=[move(1, bound, recycling), form(1, particle)],
                  publish_extent=True)


bound = cell.stock(cytosol, "recycled_surface_ldlr_ldl", U)
parts: tuple[Component, ...] = (
    RecycledReceptorLoad(receptor=surface, ligand=ldl, bound=bound, adaptor=pit,
                         recycling=internal, particle=delivered).named("l08b_recycled_ldlr_ldl"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
