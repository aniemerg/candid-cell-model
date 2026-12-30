"""Human CHD1 tandem chromodomains sample three H3K4 methyl states.

R-HSA-9943412. Human peptide assays S0021925819480125 report Kd
about 5 µM for me2 and me3 and threefold weaker me1 binding.
Use one CHD1 unit per accessible free tail. Restrict these kinetics
to CHD1. CHD2 hepatocyte totals and lifetimes do not calibrate CHD1,
and HIRA-mediated deposition remains a separate CHD2 route.
Resolve recognition only without inferring ATPase stimulation.

Move equal 0.5 U K4me0 pulses to me1 or me3 at equal soluble reader.
Follow free CHD1, KDM5C access and JADE1 retention. Include each
contact in its original methyl class and in the CHD1 balance. Assume
transient exclusion of other contacts until release. No SAM spent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kmt2a import me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class Chd1Recognition(NucleosomeContact):
    source = (
        "S0021925819480125. Assume 10 µM/U as for KDM5C, common "
        "1/(U T) capture and release Kd times capture. Transfer "
        "peptide affinities to exposed nucleosomes provisionally."
    )


reader = cell.stock(nucleus, "free_chd1", U)
contacts = tuple(cell.stock(nucleus, f"chd1_k4me{i}", U) for i in (1, 2, 3))
start: dict[Stock, Quantity] = {s: 0 * U for s in (reader, *contacts)}
parts: tuple[Component, ...] = (
    *(Chd1Recognition(reader=reader, free=mark, bound=contacts[i], release=off / T)
      .named(f"chd1_k4me{i + 1}_contact")
      for i, (mark, off) in enumerate(((me1, 1.5), (me2, 0.5), (me3, 0.5)))),
    RemodelerAccess(pool=reader).named("chd1_access"),
    pt.synthesis(reader, 0 * U / T, source="Conditional nuclear CHD1 pulse."),
    pt.degradation(reader, 0.05 / T, source="Borrow CHD2 illustrative 20 T free lifetime."),
)


# CHD1 (UniProt O14646, RHEA:13065) supplies the nucleus pool read by Chd1Recognition.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CHD1", reader, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
