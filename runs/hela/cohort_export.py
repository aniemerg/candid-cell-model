"""Endpoint inventories for an expanded HeLa run.

A cohort is an expression owner. The single gene-level chain total
includes all immature, active, inactive and complexed subpopulations.
Columns exceeding the scope of a pathway are empty. The homologous
particle column counts complete homomers, not intermediates. The
pairing column counts chains, including two per homodimer. These are
observations of the model, never a new initial condition.
"""

import csv
from collections import defaultdict
import gzip
import io

from . import promotion
from .context import ID


def registry(cell):
    b, link = cell.program, cell.coupling
    if not link:
        raise ValueError("Expanded expression inventory requires a unified cell")
    donor = promotion.bindings()
    tpm = link.cfg.template_tpm()
    routes = {r.gene: r for r in link.routes.routes} if link.routes else {}
    mechanisms = defaultdict(list)
    layers = {}
    if link.has_signal:
        from .unified import FAMILIES

        for module in FAMILIES:
            for gene, _ in (*module.GENES, *getattr(module, "REDUCTION", ())):
                mechanisms[gene].append(module.__name__.split(".")[-1])
        for j, gene in enumerate(link.nucleus.genes):
            layers[gene] = link.nucleus.refseq[j]
        for i in link.nta.indices:
            mechanisms[b.names[i]].append("N-terminal acetylation")
        for i in link.er.indices:
            mechanisms[b.names[i]].append("OST client")
        for g in link.clearance.names:
            mechanisms[g].append("DCP2")
        for i in link.degradation.broad_indices:
            mechanisms[b.names[i]].append("proteasome service")
    for i, g in enumerate(b.names):
        item = donor.get(g)
        route = routes.get(g)
        special = ""
        if g in ("QTRT1", "QTRT2"):
            special = "TGT"
            layers[g] = "QTRT processing" if cell.transit_slice is not None else "direct"
        elif g in ("SLC35F2", "SLC2A1"):
            special = "surface trafficking"
        elif g in ("LDHA", "LDHB"):
            special = "LDH"
        elif link.has_signal and g == "TFRC":
            special = "TFRC traffic"
        yield dict(
            gene=g, accession=b.accessions.get(g, ""), owner="protein" if g in b.accessions else "aggregate",
            shared_base=int(g in ID or i < link.base_count), template_geometry=layers.get(g, "direct"),
            expression_evidence=("group" if g not in b.accessions else
                "HeLa-S3 ENCODE" if (item and item.rna_fallback) or g in tpm
                else "frozen HeLa"),
            turnover_source=item.turnover_status if item else "",
            donor_references=len(item.sources) if item else 0,
            mechanisms="|".join(dict.fromkeys(mechanisms[g])),
            chain_compartment=route.site if route else "",
            delivery_steps="|".join(route.waits) if route else special,
            homomer_size=route.steps[-1][2] if route and route.steps else "",
            length_aa=b.length[i], reference_mass_pg=b.mass[i],
        )


def snapshot(trace, index):
    cell = trace.cell
    b, link = cell.program, cell.coupling
    x, t = trace.states[index], trace.times[index]
    phase, _, _, _ = cell.snapshot(x)
    info = {}
    roles = cell.rhs(t, x, trace.inputs, linear=info, expose=True)
    ready = info["ready"]
    expr = roles.expression
    arrival = roles.transcription * b.messages.birth_h
    loss = phase[0] * b.templates * b.rna_loss * roles.decay
    delivery = {}
    pair_chains = {}
    nuclear = {}
    if link.enabled:
        partition = ready.partition
        for j, route in enumerate(link.routes.routes):
            delivery[route.gene] = dict(
                immature_chains=partition.immature[j] * b.c.copies_per_u,
                post_delivery_chains=(info["totals"][link.routes.indices[j]] - partition.immature[j]) * b.c.copies_per_u,
                homomer_particles=(partition.competent[j] * b.c.copies_per_u / route.steps[-1][2]
                                    if route.steps else ""),
            )
    if link.has_signal:
        pair_chains = dict(zip(link.pairs.genes, link.pairs.reserved(x[link.paired]) * b.c.copies_per_u, strict=True))
        nuclear = dict(zip(link.nucleus.genes, x[link.rna].reshape(link.nucleus._shape).sum(axis=1), strict=True))
    if cell.transit_slice is not None:
        nuclear.update(zip(("QTRT1", "QTRT2"), cell.transit_stocks(x).sum(axis=1), strict=True))
    for i, g in enumerate(b.names):
        states = delivery.get(g, {})
        yield dict(
            time_h=t, nuclear_rna=nuclear.get(g, ""), mrna=phase[0, i] * b.templates[i],
            mrna_arriving_h=arrival[i], mrna_decay_h=loss[i],
            engaged_ribosomes=roles.ribosomes[i], starts_h=expr.starts_h[i],
            completions_h=expr.complete_h[i], chains=phase[2, i] * b.chains[i],
            chain_mass_pg=phase[2, i] * b.mass[i], intrinsic_chain_loss_h=expr.retired_h[i],
            immature_chains=states.get("immature_chains", ""),
            post_delivery_chains=states.get("post_delivery_chains", ""),
            homomer_particles=states.get("homomer_particles", ""),
            contact_pair_chains=pair_chains.get(g, ""),
            imposed_activity_factor=trace.inputs.activity[i],
        )


def export(path, traces):
    """One row per named protein or aggregate per interval boundary."""
    constants = tuple(registry(traces[0].cell))
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed:
        with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as output:
            table = None
            for k, trace in enumerate(traces):
                for i in dict.fromkeys((0, len(trace.times)-1)):
                    for base, values in zip(constants, snapshot(trace, i), strict=True):
                        record = dict(interval=k, **base, **values)
                        if table is None:
                            table = csv.DictWriter(output, fieldnames=list(record), lineterminator="\n")
                            table.writeheader()
                        table.writerow({key: f"{val:.10g}" if isinstance(val, float) else val
                                        for key, val in record.items()})
