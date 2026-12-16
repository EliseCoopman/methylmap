from methylmap.tabix import fetch_table


def process_1000Genomes(file, window):
    """The modification frequencies of the 1000 Genomes table in window (a Region)"""
    return fetch_table(file, window).set_index(["chrom", "position"])
