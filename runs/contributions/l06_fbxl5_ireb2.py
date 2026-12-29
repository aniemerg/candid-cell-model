"""Iron-dependent clearance of the IRE-binding pool of IRP2.

PMIDs 19762596 and 32126207, human FBXL5 iron sensing and structural
recognition of IRP2. Assume oxygen-replete SCF complexes with preloaded
oxidized [2Fe2S] recognition domain. Resolve only the hemerythrin diiron
site against labile loads (two Fe each, l01_iron). Model stabilization
as reversible entry into a competent state for a short closed cohort,
omitting longer term apo loss. Include active plus bound in load totals.
One already supplied cluster per SCF stays outside the labile balance.

Dock unphosphorylated IRP2 only. Docking removes its IRE repression
in l06_ireb2 until escape, while CDC14A returns modified IRP2 to the
eligible pool. Assume rapid RNA exchange. No new IRP2 production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_fem1a as lig, l09_turnover as p
from runs.contributions.l06_ireb2 import free
from runs.contributions.l09_ferritin import iron
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IronSwitch(Component):
    source = (
        "Assume unit encounter as for ferritin loading, and 2 T "
        "diiron residence in unoccupied SCF. Pool both iron additions."
    )
    apo: Stock = reads_amount(U)
    load: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * apo * load,
                 per_cycle=[spend(1, apo), spend(1, load), form(1, active)])
    unload = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, apo), form(1, load)])


class IrpRecognition(lig.Recognition):
    source = "Borrow FEM1A encounter, escape and one donor package per SCF commitment."


apo, active, bound, tagged, occupied, products = (
    cell.stock(cytosol, key, U) for key in (
        "scf_fbxl5_empty_diiron_site", "diiron_scf_fbxl5", "scf_fbxl5_irp2",
        "tagged_irp2", "proteasome_irp2", "irp2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    IronSwitch(apo=apo, load=iron, active=active),
    IrpRecognition(free=active, client=free, complexed=bound, donor=lig.donor, tagged=tagged),
    p.Access(pool=free).named("irp2_access"),
    p.Access(pool=active).named("fbxl5_access"),
    # The iron switch here and core release in l08_scf_fbxl5 both draw the empty-site SCF.
    p.Access(pool=apo).named("scf_fbxl5_empty_site_access"),
    p.Access(pool=bound).named("fbxl5_irp2_access"),
    lig.Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_irp2"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_irp2"),
)
# Optional preassembled SCF pulse, leaving baseline labile iron unchanged.
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, active, bound, tagged, occupied, products)}
