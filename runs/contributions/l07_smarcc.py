"""Build the common BAF core before allocation among three ARID routes.

R-HSA-9934027 and PMID 30343899 motivate a SMARCC dimer followed by
SMARCD and core completion. Select the human SMARCC1:SMARCC2 and
SMARCD1 choice for compatibility with l07_esbaf_arid. Homodimers and
SMARCD3 are alternatives. Order SMARCE1 before SMARCB1 provisionally
and retain completed scaffolds over the pulse. The 12900 SMARCC1
copies per primary hepatocyte (PMID 35579278 EV2 Tab3) and 23.554–
28.184 h half-lives (PMID 29449567) cannot determine free stem-cell
pools, ploidy or hours per T.

Supply monomers instead of the prebuilt scaffold. At 0.5 U each vary
SMARCD1 from 0 to 0.5 U. Follow ARID1A, ARID1B and ARID2 commitment,
and motor recruitment. Include both SMARCC chains from dimer onward,
SMARCD1 from trimer, SMARCE1 from tetramer and SMARCB1 from completed
scaffold onward. Existing GBAF cores are a separate preassembled input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_esbaf_arid import scaffold
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CoreStep(BAF45Binding):
    source = "PMID 30343899. Borrow downstream BAF45 exchange 1/(U T) and 2 T residence."


class CoreCommitment(Component):
    source = "R-HSA-9934027. Borrow 1/(U T) binding. Assume negligible completed core loss."
    partial: Stock = reads_amount(U)
    final: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=capture * partial * final,
                 per_cycle=[spend(1, partial), spend(1, final), form(1, complete)],
                 publish_extent=True)


chains = tuple(cell.stock(nucleus, "free_smarc" + key, U) for key in ("c1", "c2", "d1", "e1", "b1"))
c1, c2, d1, e1, b1 = chains
dimer = cell.stock(nucleus, "smarcc1_smarcc2", U)
trimer = cell.stock(nucleus, "smarcc1_smarcc2_smarcd1", U)
tetramer = cell.stock(nucleus, "smarcc1_smarcc2_smarcd1_smarce1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chains, dimer, trimer, tetramer)}
parts: tuple[Component, ...] = (
    *(CoreStep(scaffold=x, partner=y, assembled=z).named(f"smarcc_core_{i}")
      for i, (x, y, z) in enumerate(((c1, c2, dimer), (dimer, d1, trimer), (trimer, e1, tetramer)))),
    CoreCommitment(partial=tetramer, final=b1, complete=scaffold),
    *(RemodelerAccess(pool=s).named("smarcc_access_" + s.key.replace(".", "_"))
      for s in (*chains, dimer, trimer, tetramer)),
    *(p for s in chains for p in (
        pt.synthesis(s, 0 * U / T, source="Optional free nuclear core subunit pulse."),
        pt.degradation(s, 0.05 / T, source="Borrow free ARID1A 20 T lifetime."),
    )),
)


# SMARCB1 (UniProt Q12824) supplies the nucleus pool read by CoreCommitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SMARCB1", b1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
