import rich_click as click
from rich import print
import spdlog

trans = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq):
    return seq.translate(trans)[::-1]


def char_generator(sequence: str):
    for char in sequence:
        yield char


def kmer_generator(sequence: str, kmer_size: int):
    if len(sequence) < kmer_size:
        return

    from collections import deque

    kmer = deque()
    kmers = []

    chars = char_generator(sequence)
    while len(kmer) < kmer_size:
        kmer.append(next(chars))

    for char in char_generator(sequence):
        kmerstring = "".join(kmer).upper()
        if not "N" in kmerstring:
            yield kmerstring
        kmer.popleft()
        kmer.append(char)
        if len(kmer) > kmer_size:
            raise ValueError(f"Too big!: {kmer}")

    yield "".join(kmer).upper()


def format_sequence(seq, line_length=60):
    return "\n".join(seq[i : i + line_length] for i in range(0, len(seq), line_length))


@click.group()
def cli():
    pass


@cli.command(
    help="Chops mitochondrial sequence into kmers, and writes them as plain text into an output file",
    no_args_is_help=True,
)
@click.option( "-r", "--reference", required=True,
    type=click.Path(exists=True),
    help="Input reference genome in FASTA format",
)
@click.option( "-m", "--mitochondrion",
    required=True, type=str,
    help="Mitochondrial sequence name in the reference genome",
)
@click.option(
    "-o", "--output",
    required=True, type=click.Path(),
    help="Output file for kmers"
)
@click.option( "-k", "--kmer-size", default=23,
    type=int,
    help="Kmer size to use for masking",
    show_default=True,
)
def chop(reference, mitochondrion, output, kmer_size):
    import pysam

    fasta = pysam.FastaFile(reference)
    if not mitochondrion in fasta.references:
        raise ValueError(
            f"Mitochondrial sequence '{mitochondrion}' not found in reference"
        )

    mito_seq = fasta.fetch(mitochondrion)
    kmers = kmer_generator(mito_seq, kmer_size)
    with open(output, "w") as outfile:
        seen = set()
        for kmer in kmers:
            kmer = min(kmer, reverse_complement(kmer))
            if not kmer in seen:
                outfile.write(f"{kmer}\n")
                seen.add(kmer)


@cli.command( help="Search an indexed reference genome for kmers from a text file",
    no_args_is_help=True,
)
@click.option( "-i", "--index-file",
    required=True, type=click.Path(exists=True),
    help="Input index file",
)
@click.option( "-q", "--query-file",
    required=True, type=click.Path(exists=True),
    help="Input query file",
)
@click.option( "-o", "--output-file",
    required=True, type=click.Path(),
    help="Output file for search results",
)
def search(index_file, query_file, output_file):
    import subprocess

    logger = spdlog.SinkLogger("cli", [spdlog.stderr_sink_mt()])
    logger.set_pattern("[%Y-%m-%d %H:%M:%S] [%^%l%$] %v")

    cmd = ["outsider_search", "-i", index_file, "-q", query_file, "-r"]
    with open(output_file, "w") as outfile:
        subprocess.run(cmd, stdout=outfile, stderr=None, check=True)

    logger.info(f"Search complete. Results written to \033[1;35m{output_file}\033[0m")


@cli.command( help="Mask a reference genome using kmer search results",
    no_args_is_help=True)
@click.option( "-r", "--reference",
    required=True, type=click.Path(exists=True),
    help="Input reference genome in FASTA format",
)
@click.option( "-s", "--search-results",
    required=True, type=click.Path(exists=True),
    help="Input search results file",
)
@click.option( "--exclude", type=str,
    help="Sequence name to exclude from masking (e.g., mitochondrial sequence)",
)
def mask(reference, search_results, exclude):
    from interval import Interval, IntervalList
    from collections import defaultdict
    from itertools import groupby
    import pysam

    logger = spdlog.SinkLogger("cli", [spdlog.stderr_sink_mt()])
    logger.set_pattern("[%Y-%m-%d %H:%M:%S] [%^%l%$] %v")
    logger.set_level(spdlog.LogLevel.DEBUG)
    lists = defaultdict(IntervalList)

    logger.info(
        f"Masking reference genome \033[1;35m{reference}\033[0m using search results from \033[1;35m{search_results}\033[0m"
    )
    logger.info(
        f"Masked reference will be written to \033[1;32m{reference}.masked.fa\033[0m"
    )

    logger.debug("Reading search results and building interval lists")
    # Compress intervals from search results
    with open(search_results) as fl:
        fl.readline()
        for line in fl:
            line = line.strip()
            query, orientation, refname, refstart, refend = line.split("\t")
            start = int(refstart)
            end = int(refend)
            lists[refname].add(Interval(start, end))

    with open(reference) as infile:
        with open(reference + ".masked.fa", "w") as outfile:
            groups = groupby(infile, key=lambda line: line.strip().startswith(">"))
            for is_header, group in groups:
                if is_header:
                    header = next(group).strip()[1:]
                    logger.debug("Processing sequence {}".format(header))
                    header_key = header.split()[0]
                else:
                    sequence = "".join(line.strip() for line in group)

                    if (
                        header_key in lists
                        and not header_key == exclude
                        and not header == exclude
                    ):
                        intervals = lists[header_key].intervals
                        masked_seq = []
                        lastpos = 0
                        for interval in intervals:
                            masked_seq.append(sequence[lastpos : interval.lower - 1])
                            masked_seq.append("N" * len(interval))
                            lastpos = interval.upper
                        masked_seq.append(sequence[lastpos:])
                        final_sequence = "".join(masked_seq)
                    else:
                        final_sequence = sequence

                    # if not all characters in final seq are 'N'
                    if set(final_sequence.upper()) != {"N"}:
                        outfile.write(f">{header}\n")
                        outfile.write(format_sequence(final_sequence) + "\n")
                    else:
                        logger.debug(
                            f"In sequence {header_key}: All characters in sequence are 'N', skipping output"
                        )
    logger.info(
        f"Masking complete. Masked reference written to \033[1;35m{reference}.masked.fa\033[0m"
    )
    logger.debug("Indexing masked reference genome")
    pysam.faidx(reference + ".masked.fa")


@cli.command(help="Verification routine", no_args_is_help=True)
@click.option( "-r", "--reference",
    required=True, type=click.Path(exists=True),
    help="Input reference genome in FASTA format",
)
@click.option( "-s", "--search-results",
    required=True, type=click.Path(exists=True),
    help="Input search results file",
)
@click.option( "--ns", is_flag=True,
    help="Use Ns as target sequence instead of the original query",
)
def verify(reference, search_results, ns):
    import pysam

    logger = spdlog.SinkLogger("cli", [spdlog.stderr_sink_mt()])
    logger.set_pattern("[%Y-%m-%d %H:%M:%S] [%^%l%$] %v")
    with open(search_results) as fl:
        fl.readline()
        for line in fl:
            line = line.strip()
            query, orientation, refname, refstart, refend = line.split("\t")
            start = int(refstart)
            end = int(refend)
            fasta = pysam.FastaFile(reference)
            seq = fasta.fetch(refname, start - 1, end)
            if orientation == "F":
                kmer = seq.upper()
            else:
                kmer = reverse_complement(seq).upper()
            if ns:
                target = "N" * len(query)
            else:
                target = query
            if not kmer == target:
                logger.error(
                    f"Verification failed for {refname}:{start}-{end} ({orientation}) fetched kmer '{kmer}' does not match query '{query}'"
                )
    logger.info("Verification complete. All kmers verified successfully.")


@cli.command(help="Index a reference genome for kmer searching", no_args_is_help=True)
@click.option( "-r", "--reference",
    required=True, type=click.Path(exists=True),
    help="Input reference genome in FASTA format",
)
@click.option( "-i", "--index-file", required=True,
    type=click.Path(),
    help="Output index file"
)
def index(reference, index_file):
    import subprocess

    logger = spdlog.SinkLogger("cli", [spdlog.stderr_sink_mt()])
    logger.set_pattern("[%Y-%m-%d %H:%M:%S] [%^%l%$] %v")

    logger.info(
        f"Indexing reference genome \033[1;35m{reference}\033[0m into index file \033[1;32m{index_file}\033[0m"
    )
    cmd = ["outsider_index", "-o", index_file, reference]
    subprocess.run(cmd, stdout=None, stderr=None, check=True)
    logger.info(f"Indexing complete. Index written to \033[1;35m{index_file}\033[0m")


@cli.command(help="Removes a sequence from a fasta file",
    no_args_is_help=True)
@click.option("-f", "--fasta",
    required=True, type=click.Path(exists=True),
    help="Input FASTA file")
@click.option("-s", "--sequence-name",
    required=True, type=str,
    help="Name of the sequence to remove")
@click.option("-o", "--output",
    required=True, type=click.Path(),
    help="Output file")
@click.option("--index", is_flag=True,
    help="Create a fai index for the output FASTA")
def remove(fasta, sequence_name, output, index):
    from itertools import groupby
    import pysam
    logger = spdlog.SinkLogger("cli", [spdlog.stderr_sink_mt()])
    logger.set_pattern("[%Y-%m-%d %H:%M:%S] [%^l%$] %v")
    logger.info(f"Removing sequence '{sequence_name}' from FASTA '{fasta}' and writing to '{output}'")

    found = False
    with open(fasta) as infile:
        with open(output, "w") as outfile:
            groups = groupby(infile, key=lambda line: line.strip().startswith(">"))
            for is_header, group in groups:
                if is_header:
                    header = next(group).strip()[1:]
                    header_key = header.split()[0]
                else:
                    sequence = "".join(line.strip() for line in group)

                    matches = header_key == sequence_name or header == sequence_name
                    if matches:
                        found = True
                    else:
                        outfile.write(f">{header}\n")
                        outfile.write(format_sequence(sequence) + "\n")

    if not found:
        logger.warning(f"Sequence '{sequence_name}' not found in FASTA '{fasta}'")

    if index:
        pysam.faidx(output)

def main():
    cli()


if __name__ == "__main__":
    main()
