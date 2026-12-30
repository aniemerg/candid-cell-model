"""One cytosolic C3 pair exchanges reducing equivalents with LDH and PHGDH.

R03 P21695 row 202839 (cytosol), GO:0141152 and RHEA:11092 specify
the NAD pair. Exclude NADP from this comparison. NIST 10.1063/1.555939
p. 529, EC 1.1.1.8, 58YOU/PAC, reports apparent equilibrium ratio
[DHAP][NADH]/([glycerol 3-phosphate][NAD+]) = 3.07e-5 at pH 7.0,
309.70 K, phosphate buffer. Borrow that dimensionless ratio for dilute
opposing requests in one volume before resource limits are applied.

P21695, PMID 16460752.
Read inorganic sulfate in the cytosolic PAPSS1 substrate pool,
separate from sulfate esters, PAPS and matrix sulfate. Use a
common inhibitory factor with an assumed 1 U midpoint and
0.5 residual activity. Both directions slow equally at matched
inputs. This preserves the borrowed equilibrium ratio. The assay
does not establish cytosolic ion activity or an inhibition scale.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l08_slc13a1 import inside as feedback_sulfate
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_fbp2 import dhap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicGPD1(Component):
    source = (
        "P21695, PMID 16460752. Assume rapid regulatory occupancy. "
        "Use a buffered proton pool and the same synthetic unit-pool "
        "reduction timescale as MDH2 (0.5/T)."
    )
    active: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    residual = parameter(0.5, within=(0, 1))
    _weight = sulfate / signal_half
    _response = (1 + residual * _weight) / (1 + _weight)
    reduction = parameter(0.5 / (U * U * T), nonnegative=True)
    equilibrium = parameter(0.0000307, nonnegative=True)
    reduce = cycle(
        rate=reduction * _response * active * ketone * reduced,
        per_cycle=[spend(1, ketone), spend(1, reduced), form(1, alcohol), form(1, oxidized)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=equilibrium * reduction * _response * active * alcohol * oxidized,
        per_cycle=[spend(1, alcohol), spend(1, oxidized), form(1, ketone), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gpd1", U)
reaction = CytosolicGPD1(
    sulfate=feedback_sulfate,
    active=active,
    alcohol=glycerol3p,
    ketone=dhap,
    oxidized=nad,
    reduced=nadh,
)
# GPD1 forms a 2-chain enzyme. Mature GPD1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gpd1_assembly = homomer(
    "GPD1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P21695 (GPD1), RHEA:11092. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(gpd1_assembly.chain, 0.05 * U / T, source="Assume balanced active dimer delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume a 20 T functional lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Compare zero reduction coefficient at fixed FBP input. Net reduction
# adds one glycerol phosphate and regenerates one NAD+ per consumed DHAP.
start: dict[Stock, Quantity] = {active: 1 * U}
parts = (*parts, *gpd1_assembly.parts)
start.update(gpd1_assembly.start)
