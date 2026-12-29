"""Finish CORVET as a hexamer: a class-C core that HOPS also needs, plus
the VPS3:VPS8 pair, giving the early-endosome tether this cell was using
as a dimer.

CPX-6213 (Complex Portal, human, ECO:0005547) is the CORVET tethering
complex: VPS8 Q8N3P4, TGFBRAP1 Q8WUH2, VPS33A Q96AX1, VPS16 Q9H269, VPS11
Q9H270 and VPS18 Q9P253, one copy each. Four of those six are the class-C
core that CORVET and HOPS share; only VPS8 and TGFBRAP1 (VPS3) are
CORVET-specific, standing where VPS41 and VPS39 stand in HOPS.

What was here. The two halves existed separately and never met.
l09_vps16 builds the HOPS precursor from VPS16, VPS18, VPS41 and a
VPS11:VPS39 pair; l09_vps33a adds VPS33A to that precursor and runs the
fusion of a docked STX7/VAMP7 cargo. On the other side l09_tgfbrap1
assembles released TGFBRAP1 with unpaired VPS8 into `available_vps3_vps8`,
and l11_vps8 uses that as the tether that moves early endosomal beta1
integrin into the recycling endosome with SNARE pairing. So the tether was
a dimer of the two accessory subunits with no class-C core under it. This
change builds the core, requires it for a competent tether, and leaves
both existing routes untouched.

Which component is limiting, and what competing assembly draws from the
same stock. HOPS, for four of the six subunits. VPS16
(`available_vps16`), VPS18 (`active_endosomal_vps18`) and VPS33A
(`free_vps33a`) are each now drawn on by the HOPS precursor or HOPS
completion and by this core assembly, so at fixed subunits a cell that
builds more CORVET builds less HOPS and loses late-endosomal STX7/VAMP7
fusion, and the reverse. VPS11 was not separable before -- the cell held
it only as the `vps11_vps39` pair that commits it to HOPS -- so a free
VPS11 pool is declared here, and it is the subunit that decides which
complex the core can become. The accessory pair is contested too: VPS3
and VPS8 are taken from the same `released_tgfbrap1` and `unpaired_vps8`
pools that the dimeric assembly in l09_tgfbrap1 uses, and in that module
VPS3 is also the SMAD4 carrier, so tether assembly competes with SMAD4
delivery for it.

What the completed assembly does. It is the tether. One hexamer is
produced as one unit of `available_vps3_vps8`, the stock l11_vps8 already
consumes, so the fusion step that carries early endosomal beta1 integrin
into the recycling endosome and converts a ready SNARE set to cis is
driven by a complete CORVET rather than by a dimer, with no change to that
module. The stock name is older than this change and now under-describes
its contents; a hexamer and a dimer are both counted in it, which is
exactly the comparison this supports. Vary the class-C subunits at fixed
VPS3 and VPS8 and compare beta1 internalisation and NSF-dependent SNARE
reuse against HOPS-dependent delivery.

Quantities. Measured: nothing usable. The packet gives primary human
hepatocyte totals of 6.83e+04 VPS33A, 4.71e+04 VPS16 and 3.17e+04 VPS18
copies per cell (PMID 35579278 EV2 Tab3 rows 7957, 8959, 9724). They are
whole-cell with no ploidy correction, no cytosolic or membrane fraction,
no assembled fraction and no copies-to-U mapping, and they already show
why: a 1:1:1 complex cannot account for a greater-than-twofold spread
across its own subunits, so most of each pool is unassembled or doing
something else. Their ordering is worth recording -- VPS33A above VPS16
above VPS18 -- and no amount is set from them; all three subunit pools
keep their owners' supplies. The entry's references (PMID 23351085, PMID
31092635, PMID 29778605) and its ECO:0005547 code establish the
composition and the 1:1 stoichiometry that is used, not kinetics.
Borrowed: the 1/(U U T) three-partner capture and 1/(U T) join of the HOPS
precursor in l09_vps16, reused unchanged so the two complexes assemble on
identical terms and the outcome is set by subunit supply; and the 0.2/T
orphan loss this cell uses for unpaired subunits. Assumed: the assembly
order, core first and accessory pair last, which follows the HOPS route's
order rather than any measurement, and irreversible assembly, as every
other complex-assembly route here assumes. Limiting cases: nothing
disassembles a finished tether back into subunits, and no membrane,
Rab5 or PI3P requirement is placed on the core, although CORVET is a Rab5
effector -- l11_vps8's fusion already carries the compartment identity, so
adding it here would double it. l09_tgfbrap1 keeps its dimer-only
assembly, which is the lumped version of this route; set it aside when
comparing hexamer assembly, as l05_atp8b2 and l11_cdc50b ask for their own
preassembled backgrounds. Implemented without execution on an illustrative
U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_tgfbrap1 import vps3, vps8
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps16 import v16
from runs.contributions.l09_vps18 import enzyme as v18
from runs.contributions.l09_vps33a import subunit as v33
from runs.contributions.l11_vps8 import tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClassCCore(Component):
    source = (
        "CPX-6213 with CPX-6212 for HOPS: VPS11, VPS16, VPS18 and "
        "VPS33A are the shared core of both tethers. Borrow the "
        "1/(U U T) three-partner capture of the HOPS precursor in "
        "l09_vps16 for VPS11 with VPS16 and VPS18, then its 1/(U T) "
        "join for VPS33A, so CORVET and HOPS assemble on identical "
        "terms. Order is assumed, taken from the HOPS route rather "
        "than measured; the references establish composition and 1:1 "
        "stoichiometry only. Irreversible, as the HOPS precursor also "
        "assumes, so a finished core does not give its subunits back."
    )
    eleven: Stock = reads_amount(U)
    sixteen: Stock = reads_amount(U)
    eighteen: Stock = reads_amount(U)
    thirty_three: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    join = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * eleven * sixteen * eighteen,
                    per_cycle=[move(1, eleven, trio), spend(1, sixteen), spend(1, eighteen)])
    complete = cycle(rate=join * trio * thirty_three,
                     per_cycle=[move(1, trio, core), spend(1, thirty_three)], publish_extent=True)


class CorvetCompletion(Component):
    source = (
        "CPX-6213: VPS8 and TGFBRAP1 are the two CORVET-specific "
        "subunits, standing where VPS41 and VPS39 stand in HOPS. "
        "Borrow the 1/(U T) join of l09_vps16 for the accessory pair, "
        "taken one at a time from the same free pools the dimeric "
        "assembly of l09_tgfbrap1 uses, so the hexamer and the dimer "
        "compete for them. The product is one unit of the tether stock "
        "l11_vps8 consumes, so the existing early-to-recycling fusion "
        "is driven by a complete complex without any change there. "
        "Irreversible; no partial hexamer is released."
    )
    core: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    five_subunit: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    join = parameter(1 / (U * T), nonnegative=True)
    add_eight = cycle(rate=join * core * eight,
                      per_cycle=[move(1, core, five_subunit), spend(1, eight)])
    add_three = cycle(rate=join * five_subunit * three,
                      per_cycle=[spend(1, five_subunit), spend(1, three), form(1, complete)],
                      publish_extent=True)


# Each state counts its subunits once: trio holds VPS11, VPS16 and VPS18; core
# adds VPS33A; the five-subunit form adds VPS8; the finished hexamer adds VPS3
# and is counted in the existing tether stock.
eleven, trio, core, five = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_vps11", "vps11_vps16_vps18", "corvet_hops_class_c_core",
        "class_c_core_vps8",
    )
)
parts: tuple[Component, ...] = (
    # Core assembly competes with orphan loss on free VPS11, and VPS8 addition
    # with VPS3 addition on nothing else, so only VPS11 and the core need a
    # policy here; the shared subunit pools keep their owners' policies.
    Access(pool=eleven).named("l11b_vps11_access"),
    ClassCCore(eleven=eleven, sixteen=v16, eighteen=v18, thirty_three=v33,
               trio=trio, core=core).named("l11b_corvet_class_c_core"),
    CorvetCompletion(core=core, eight=vps8, five_subunit=five, three=vps3,
                     complete=tether).named("l11b_corvet_completion"),
    synthesis(eleven, 0 * U / T, source=(
        "Optional folded VPS11. Zero by default: no translation of it exists "
        "to reuse, and the hepatocyte totals in the packet cover VPS33A, VPS16 "
        "and VPS18 only, none of them mappable to U. The cell's other VPS11 is "
        "the vps11_vps39 pair of l09_vps16, already committed to HOPS.")),
    degradation(eleven, 0.2 / T, source=(
        "Assume a 5 T orphan lifetime for unassembled VPS11, following the "
        "orphan convention this cell uses for unpaired subunits. No measured "
        "VPS11 half-life accompanied the complex.")),
)
# Empty by default; the route runs only when the class-C subunits are supplied.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
