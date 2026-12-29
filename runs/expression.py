"""Follow two newly expressed cohorts in the shared cell, starting without either RNA.

Run with python -m runs.expression. The 4 T comparison uses arbitrary units.
The alternative runs change one locus weight through its opening rate.
"""

from cellmodel import Approximate, Known, Quantity, Result, Run, T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, transcription as tx, translation as tl

COLUMNS = (
    ('ACTB export', tx.actb.export.total), ('ACTB made', tl.actb.complete.extent),
    ('Filament', d.filament), ('ALDH2 export', tx.aldh2.export.total),
    ('ALDH2 made', tl.aldh2.complete.extent), ('Tetramers', d.tetramer),
)


def comparison(plan: Run | None = None) -> tuple[Result, Result, Result]:
    plan = plan or sc.expanded

    def shut(gene: tx.Transcript, label: str) -> Result:
        return plan.with_parameters({gene.activation: 0 / (U * T)}, label=label).execute()

    results = plan.execute(), shut(tx.actb, 'ACTB closed'), shut(tx.aldh2, 'ALDH2 closed')
    for result in results:
        if result.status != 'settled':
            raise RuntimeError(f'{result.run.label} ended with {result.status}')
    return results


def main() -> None:
    print('Illustrative 4 T comparison (U). Export and production are cumulative.')
    print(f'{"Loci":<15}', *(f'{name:>14}' for name, _ in COLUMNS))
    for name, result in zip(('Both', 'ACTB closed', 'ALDH2 closed'), comparison()):
        row = []
        for _, handle in COLUMNS:
            answer = result.value(handle)
            if not isinstance(answer, (Approximate, Known)) or not isinstance(answer.value, Quantity):
                raise ValueError(f'{handle} has no amount: {answer}')
            row.append(f'{float(answer.value.value):14.7g}')
        print(f'{name:<15}', *row)


if __name__ == '__main__':
    main()
