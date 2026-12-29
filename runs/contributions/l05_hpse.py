"""Surface heparan chains can retain or shed a growth factor cohort.

Q9Y251 GO:0030305 IDA 767336–7 (PMID 12927802) motivates mature HPSE.
PMID 12038989 observed extracellular bFGF release from smooth muscle
matrix with platelet products. Borrow that possibility for an optional
pericellular cohort, without assuming the soluble material is free FGF2.

Supply SULF1 original chains and external FGF2 together. Compare zero
versus positive active HPSE arrival. Track SULF1 editing and uptake.
A cut leaves a proximal stub and one distal 6-O-sulfated tracer fragment.
Count FGF2 across free, surface-bound and shed-bound forms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_sulf1 import original
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCleavage(Component):
    source = (
        "Assume one binding domain distal to a cleavable internal GlcA "
        "link per supplied chain. Occupied chains pause editing and uptake "
        "until dissociation or shedding. Buffered water. Use illustrative "
        "binding midpoint 0.5 U and 2 T residence matching uptake time. "
        "At unit HPSE match SULF1 hydrolysis hazard. Share chains up to "
        "3/T to allow concurrent editing, uptake, capture and cleavage."
    )
    active: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    stump: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    complex_shed: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(chain, capacity=ceiling * chain, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * chain * ligand,
                    per_cycle=[spend(1, chain), spend(1, ligand), form(1, bound)])
    release = cycle(rate=dissociation * bound,
                    per_cycle=[spend(1, bound), form(1, chain), form(1, ligand)])
    trim = cycle(rate=hydrolysis * active * chain,
                 per_cycle=[spend(1, chain), form(1, stump), form(1, shed)], publish_extent=True)
    liberate = cycle(rate=hydrolysis * active * bound,
                     per_cycle=[spend(1, bound), form(1, stump), form(1, complex_shed)], publish_extent=True)


active = cell.stock(cytosol, "external_mature_hpse", U)
fgf2 = cell.stock(cytosol, "external_fgf2", U)
retained = cell.stock(cytosol, "surface_hs_fgf2", U)
stub = cell.stock(cytosol, "surface_hs_stub", U)
fragment = cell.stock(cytosol, "shed_hs_glcns6s", U)
complexed = cell.stock(cytosol, "shed_hs_glcns6s_fgf2", U)
reaction = SurfaceCleavage(active=active, chain=original, ligand=fgf2, bound=retained,
                           stump=stub, shed=fragment, complex_shed=complexed)
supply = synthesis(active, 0 * U / T, source="Optional local arrival under permissive pH and maturation.")
loss = degradation(active, 0.1 / T, source="Borrow extracellular SULF1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, fgf2, retained, stub, fragment, complexed)}
