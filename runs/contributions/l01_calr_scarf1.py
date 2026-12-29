"""P27797 calreticulin and Q14162 SCARF1 (SREC-I). The step behind the
reported positive effect is receptor-mediated uptake: SCARF1 binds
extracellular calreticulin and takes it in. What changes for SCARF1's
other route is availability. A receptor carrying calreticulin is not
carrying oxidized LDL, so the l11_scarf1 tracer uptake falls and less
cholesteryl ester reaches the lysosomal LIPA pool that l11_msr1 feeds,
leaving MSR1 as the remaining route for the particle.

PMID 15371419 (Berwin 2004; scavenger receptor expressing cells)
reports SREC-I as an endocytic receptor for calreticulin. Demonstrated:
the binding and the uptake. Assumed: 1:1 capture, and the rates, which
are the l11_msr1 Scavenging values that l11_scarf1 already uses for
oxidized LDL, so the two ligands compete for the receptor on equal
terms and the split follows their amounts. No affinity difference is
invented.

Physiological form and compartment. The calreticulin this receptor
sees is outside the cell, released by other cells; the cell's own
calreticulin is the ER-lumen chaperone and is untouched here. There is
no release route, so the outside pool is a supplied pulse, as for the
cell's other external ligands, and the hepatocyte total of 1.32e7
copies per cell in the entry counts the ER chaperone and is not used
for it. Taken-up calreticulin goes to its own internalized stock
rather than to the cholesteryl ester pool, since it is a protein and
not a lipid particle; its degradation is not modeled, which is an
unknown and not a zero. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_msr1 import Scavenging
from runs.contributions.l11_scarf1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalreticulinUptake(Scavenging):
    source = (
        "PMID 15371419 gives the binding and the uptake, no affinity. "
        "The l11_msr1 values unchanged, as l11_scarf1 uses them: "
        "1/(U T) capture, 0.5/T release and 0.5/T internalization with "
        "receptor return, so calreticulin and oxidized LDL compete for "
        "SCARF1 at the same per-encounter rate."
    )


# Owned here: outside calreticulin, the receptor-bound form and the
# internalized protein. Surface SCARF1 keeps its owner, l11_scarf1; it
# gained a second consumer here, so its one policy was added there.
outside = cell.stock(cytosol, "outside_calreticulin", U)
bound = cell.stock(cytosol, "scarf1_calreticulin", U)
internal = cell.stock(cytosol, "internalized_calreticulin", U)
parts: tuple[Component, ...] = (
    CalreticulinUptake(particle=outside, receptor=receptor, bound=bound,
                       ester=internal).named("l01_scarf1_calreticulin_uptake"),
    Access(pool=outside).named("l01_outside_calreticulin_access"),
)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U, internal: 0 * U}
