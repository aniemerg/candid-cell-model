"""Optional elongation window before acquisition of basal body competence.

Q0P6D6 row 383613 (IMP), PMID 37934472. CCDC15 depletion reduced
centrosomal POC1B but increased POC5. Follow only a POC1B-like cohort.
Use recruited scaffold as an illustrative proxy for later competence,
without assuming a direct CPLANE interaction or measuring length in nm.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_cplane import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GrowthWindow(Component):
    source = (
        "Assume mobile CCDC15 exchanges with a pre-existing inner scaffold "
        "while a finite set of elongation opportunities either incorporates "
        "material or closes. Ignore turnover during assembly. Allow some "
        "positioning of pre-existing basal bodies even without this pulse."
    )
    soluble: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    built: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    cplane: Stock = reads_amount(U)
    # With equal localization hazards half the scaffold pool resides.
    # At unit material and 0.5 U resident, incorporation initially
    # matches a 0.5/T closure hazard. All timescales synthetic.
    arrival = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    basal = parameter(0.25 / (U * T), nonnegative=True)
    support = parameter(0.5 / (U * U * T), nonnegative=True)
    stop = parameter(0.5 / T, nonnegative=True)
    positioning = parameter(0.5 / T, nonnegative=True)
    improvement = parameter(1 / (U * T), nonnegative=True)
    dock = flow(source=soluble, target=resident, rate=arrival * soluble)
    leave = flow(source=resident, target=soluble, rate=release * resident)
    recruit = cycle(rate=(basal + support * resident) * material * vacant,
                    per_cycle=[spend(1, material), spend(1, vacant), form(1, built)])
    finish = flow(source=vacant, target=closed, rate=stop * vacant)
    access = share(cplane, capacity=(positioning + improvement * built) * cplane, grant=proportional)


soluble = cell.stock(cytosol, "mobile_ccdc15", U)
resident = cell.stock(cytosol, "centriolar_ccdc15", U)
material = cell.stock(cytosol, "available_poc1b", U)
vacant = cell.stock(cytosol, "open_centriole_sites", U)
built = cell.stock(cytosol, "incorporated_poc1b", U)
closed = cell.stock(cytosol, "closed_centriole_sites", U)
growth = GrowthWindow(soluble=soluble, resident=resident, material=material, vacant=vacant,
                      built=built, closed=closed, cplane=mobile).named("ccdc15_growthwindow")
parts: tuple[Component, ...] = (growth,)
# Add soluble, material and vacant at 1 U each with mobile CPLANE and
# abundant filament. Built counts in material and growth-site balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (soluble, resident, material, vacant, built, closed)}
