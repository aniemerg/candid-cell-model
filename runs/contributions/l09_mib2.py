"""A sender-side DLL1 pulse competes for dynamin and ubiquitin.

Q96AX9. Mind Bomb-2 Is an E3 Ligase for Notch Ligand (JBC, PII
S0021925820691815) supports mouse Mib2-dependent modification
and redistribution of Xenopus Delta. Treat human DLL1 as a
conditional extrapolation. Do not use this cell's own DLL1 as
the neighboring ligand in l05_mir449. Compare CDH1 uptake at
matched DLL1 translation and dynamin supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l06_dll1 import precursor
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_serpinb13 import loaded, idle, gdp, phosphate_c
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DeltaTraffic(Component):
    source = (
        "Borrow NOTCH1 2 T surface delivery after translation, "
        "lumping maturation. Assume permissive adaptors, one "
        "dynamin GTP equivalent and 1 T uptake at unit loaded "
        "dynamin as in l09_dtx4. Buffer water and protons."
    )
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    maturation = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=precursor, target=surface, rate=maturation * precursor)
    enter = cycle(rate=uptake * tagged * loaded,
                  per_cycle=[move(1, tagged, internal), move(1, loaded, idle),
                             form(1, gdp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_accessible_mib2", U)
surface = cell.stock(cytosol, "surface_dll1", U)
tagged = cell.stock(cytosol, "surface_ub_dll1", U)
internal = cell.stock(cytosol, "endosomal_ub_dll1", U)
route = DeltaTraffic(precursor=precursor, surface=surface, tagged=tagged, internal=internal,
                     loaded=loaded, idle=idle, gdp=gdp, pi=phosphate_c)
tag = Tagging(ligase=active, donor=donor, client=surface, tagged=tagged).named("tag_dll1")
parts: tuple[Component, ...] = (
    route, tag, Access(pool=precursor).named("dll1_precursor_access"),
    synthesis(active, 0 * U / T, source="Optional MIB2 pulse on the cytosolic face."),
    degradation(active, 0.1 / T, source="Borrow DTX4 10 T lifetime."),
)
# Tagged and internal each hold one DLL1 and one donor package.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, surface, tagged, internal)}
