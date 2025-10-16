import rich_click as click
from rich import print

def impl(reference):
    print(f"Masking reference genome: [red]{reference}")

@click.command(help="Mask mitochondrial sequence from reference genome", no_args_is_help=True)
@click.option("-r", "--reference", required=True, type=click.Path(exists=True), help="Input reference genome in FASTA format")
def main(reference):
    impl(reference)


if __name__ == "__main__":
    main()
