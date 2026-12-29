"""R-HSA-5654679. CBL tags the active FGFR3 dimer and the FRS2 on it.

The Reactome reaction has CBL ubiquitinate both FRS2 and FGFR3 in the
ligand-bound receptor complex, as negative regulation of FGFR3 signalling.
PMID 11997436 (Wong et al. 2002, abstract not read here; the reaction's
reference for FRS2 ubiquitination by Cbl) and PMID 12815057 (second
reference, also not read) are cited by the event; nothing is taken from
either beyond the reaction Reactome records, and that is stated rather
than dressed up as read evidence.

l05_fgfr3c builds the activated FGFR3c dimer from heparan-bound FGF2 and
sends it to PLCG1, with nothing to end it except the free-receptor loss of
its surface pool. l05_frs2 keeps a free FRS2 adapter, used there on TrkA.
Active c-CBL sits in l12_spry2 with SPRY2 and EGFR as its clients and the
l09_fem1a packages as its donors. The three were unconnected.

Here CBL docks each of the two clients in turn and spends one package on
each. The tagged FRS2 takes a free proteasome slot of l09_turnover and
leaves as peptide equivalents. The tagged receptor is held as an
endpoint: ubiquitinated receptors are sorted into the endosome, and this
cell has that route only for EGFR (l09_cbl_cin85 and l09_gga3), so the
FGFR3 sorting step is not built and the pool only fills.

How the amount available changes. The activated dimer is withdrawn from
PLCG1 signalling, so the lipase marks fewer substrates. Free FRS2 is the
sharper competition: the same pool feeds the TrkA relay of l05_frs2, so
CBL tagging under FGF takes adapter away from NGF signalling, which is the
kind of crosstalk this reaction creates. Upstream, CBL is split with SPRY2
and EGFR, and the packages with every cytosolic ligase here, so an FGFR3
load slows those. Released partners: CBL returns at each transfer and is
protected from its free loss while docked, the package is spent, and the
proteasome slot returns at processing.

FGF2, the receptor and CBL all start at zero, so the default cell is
unchanged. Supply the FGF2 pulse with CBL and compare activated dimers,
PLCG1 marks, free FRS2 and TrkA relay output. Count a docked complex as
one client and one CBL. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_turnover as p
from runs.contributions.l05_fgfr3c import active as dimer
from runs.contributions.l05_frs2 import frs
from runs.contributions.l09_erad import Delivery
from runs.contributions.l12_spry2 import CblRecognition, active as cbl, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FgfrClientRecognition(CblRecognition):
    source = (
        "R-HSA-5654679. Reuse the l12_spry2 recognition unchanged, itself "
        "the l09_fem1a scheme: 1 T docking at unit CBL, 2 T escape and one "
        "precharged package per client at 1/(U T), with chain topology "
        "pooled. Equal affinity for the receptor and the adapter is assumed, "
        "as l12_spry2 assumes it for its own two clients, and no rate is "
        "reported for either here. Whether CBL reaches FRS2 directly or "
        "through GRB2 is not resolved; the free adapter is taken as the "
        "client, so the complex is not held together in this step."
    )


adapter = frs[0]
docked_receptor, docked_adapter, tagged_receptor, tagged_adapter, busy, products = states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "c_cbl_fgfr3c_dimer", "c_cbl_frs2", "ubiquitinated_fgfr3c_dimer",
        "ubiquitinated_frs2", "proteasome_frs2", "frs2_peptide_equivalents",
    )
)
# The dimer keeps its policy in l05_fgfr3c, free FRS2 its own in l05_frs2,
# CBL and the packages theirs in l12_spry2 and l09_fem1a, and the slots
# theirs in l09_turnover.
parts: tuple[Component, ...] = (
    FgfrClientRecognition(free=cbl, client=dimer, complexed=docked_receptor, donor=donor,
                          tagged=tagged_receptor).named("l09_cbl_fgfr3c"),
    FgfrClientRecognition(free=cbl, client=adapter, complexed=docked_adapter, donor=donor,
                          tagged=tagged_adapter).named("l09_cbl_frs2"),
    Delivery(extracted=tagged_adapter, available=p.free, occupied=busy).named("l09_deliver_frs2"),
    p.Process(bound=busy, free=p.free, products=products).named("l09_process_frs2"),
    *(p.Access(pool=s).named(f"l09_cbl_fgfr3_access_{i}")
      for i, s in enumerate((docked_receptor, docked_adapter))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
