#!/usr/bin/env python
'''
Construct and visualize a 16S rRNA phylogenetic tree with growth
temperatures.

Usage:
    build_tree.py --table FILE --seqs FILE \
                  --outtree FILE --outvis FILE

Arguments:
    --table    TSV file with organisms and their growth temperatures.
    --seqs     FASTA multiple sequence alignment (MSA) of 16S rRNA.
    --outtree  Output tree in Newick format.
    --outvis   Tree visualization image file.
'''

import argparse
import csv
import toytree, toyplot
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor
from Bio.Phylo.TreeConstruction import DistanceCalculator

# Kolory slupkow wedlug grupy temperaturowej
COLORS = [
    (20,  'steelblue'),    # psychrofile:    ponizej 20 C
    (45,  'lightgray'),    # mezofile:       20-45 C
    (80,  'orange'),       # termofile:      45-80 C
    (999, 'firebrick'),    # hipertermofile: powyzej 80 C
]


def parse_args() -> argparse.Namespace:
    '''
    Parse command-line arguments.

    Returns:
        argparse.Namespace with attributes:
            table    (str) - TSV table with organisms and temperatures
            seqs     (str) - aligned 16S rRNA sequences in FASTA format
            outtree  (str) - output Newick tree file
            outvis   (str) - output tree visualization file
    '''

    parser = argparse.ArgumentParser()
    parser.add_argument('--table', type=str, required=True,
        help='TSV file with organisms and growth temperatures')
    parser.add_argument('--seqs', type=str, required=True,
        help='FASTA multiple sequence alignment (MSA) file')
    parser.add_argument('--outtree', type=str, required=True,
        help='Computed tree in Newick format')
    parser.add_argument('--outvis', type=str, required=True,
        help='Tree visualisation')

    args = parser.parse_args()
    return args


def read_temperatures(table_fpath: str) -> dict:
    '''
    Read growth temperatures from the table of organisms.

    Missing or empty values are skipped, so organisms without a known
    temperature simply get no bar in the figure.

    Args:
        table_fpath (str):
            TSV file with columns organism and temperature.

    Returns:
        Dictionary mapping organism names to growth temperatures.
    '''

    temps = {}
    with open(table_fpath, newline='', encoding='utf-8-sig') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            # Brakujaca kolumna daje None, pusta komorka pusty tekst
            value = (row.get('temperature') or '').strip()
            if value:
                temps[row['organism']] = float(value)

    print(f'Wczytano temperatury dla {len(temps)} organizmow')
    if not temps:
        print('Uwaga: kolumna temperature jest pusta, '
              'wszystkie slupki beda zerowe')

    return temps


def construct_tree(seqs_fpath: str) -> Phylo.BaseTree.Tree:
    '''
    Construct a neighbour-joining phylogenetic tree from a
    multiple sequence alignment.

    Args:
        seqs_fpath (str):
            FASTA alignment file.

    Returns:
        Bio.Phylo tree object.
    '''

    aln = AlignIO.read( open(seqs_fpath) , 'fasta')
    constructor = DistanceTreeConstructor()
    calculator  = DistanceCalculator('identity')
    dm = calculator.get_distance(aln)
    tree = constructor.nj(dm)
    return tree


def temp_color(temperature: float) -> str:
    '''
    Return the bar colour corresponding to a growth temperature group.

    Args:
        temperature (float):
            Optimal growth temperature in degrees Celsius.

    Returns:
        Colour name as a string.
    '''

    for limit, colour in COLORS:
        if temperature < limit:
            return colour
    return COLORS[-1][1]


def draw_tree(tree, temps: dict) -> toyplot.canvas.Canvas:
    '''
    Create a graphical representation of the phylogenetic tree.

    The figure contains:
      - a 16S rRNA phylogenetic tree with branch lengths
      - a bar chart showing the optimal growth temperature of each organism

    Args:
        tree:
            Toytree tree object.
        temps:
            Dictionary mapping organism names to growth temperatures.

    Returns:
        toyplot.Canvas containing the visualisation.
    '''

    # Scale figure height according to the number of tips.
    height = tree.ntips * 30
    canvas = toyplot.Canvas(width=1000, height=height)
    canvas.style['background-color'] = 'white'

    # Left panel: phylogenetic tree.
    # Right panel: growth temperature of each organism.
    ax1 = canvas.cartesian(bounds=(10,  650, 20, height-40))
    ax2 = canvas.cartesian(bounds=(660, 970, 10, height-30))

    ax1.show = False

    ax2.y.show = False
    ax2.x.show = True
    ax2.x.ticks.show = True
    ax2.x.label.text = 'Topt [C]'

    # Temperatures in the same order as the tree tips.
    labels = tree.get_tip_labels()
    values = [temps.get(label, 0) for label in labels]

    # Draw horizontal bars showing the growth temperature,
    # coloured according to the temperature group.
    ax2.bars(
        range(tree.ntips), values,
        color = [temp_color(value) for value in values],
        along = 'y'
    )

    # Draw the phylogenetic tree.
    tree.draw(
        axes = ax1, tip_labels_align = True,
        edge_align_style = {
            'stroke'           : 'lightgray',
            'stroke-width'     : 0.8,
            'stroke-dasharray' : '1,1'
        },
        tip_labels_style = {
            'font-family'  : 'Monospace',
            'font-size'    : 11,
            'anchor-shift' : 10
        },
    )

    # Add distance scale bar.
    tree.annotate.add_axes_scale_bar(ax1)

    return canvas


def tree() -> None:
    '''
    Generate a 16S rRNA phylogenetic tree and its visualization.

    The function:
      1. Builds a neighbour-joining tree from aligned 16S rRNA sequences.
      2. Saves the tree in Newick format.
      3. Reads growth temperatures of the analysed organisms.
      4. Generates a combined tree and temperature visualization.
      5. Saves the resulting figure.
    '''

    args = parse_args()

    # Construct phylogenetic tree from aligned sequences.
    tree = construct_tree(args.seqs)

    # Save the generated tree in Newick format.
    Phylo.write(tree, args.outtree, 'newick')

    # Load growth temperatures of the analysed organisms.
    temps = read_temperatures(args.table)

    # Load the saved tree into Toytree for visualization.
    tree = toytree.tree(args.outtree)

    # Create and save the final figure.
    canvas = draw_tree(tree, temps)
    toytree.save(canvas, args.outvis)

    print(f'Zapisano {args.outtree} i {args.outvis}')


if __name__ == '__main__':
    tree()