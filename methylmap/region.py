class RegionError(ValueError):
    """A region that is not chrom:start-end with start <= end"""


class Region(object):
    def __init__(self, region=None, tup=None):
        if tup:
            self.chromosome, self.begin, self.end = tup
        else:
            try:
                self.chromosome, interval = region.replace(",", "").split(":")
                try:
                    # see if just integer chromosomes are used
                    self.chromosome = int(self.chromosome)
                except ValueError:
                    pass
                self.begin, self.end = [int(i) for i in interval.split("-")]
            except (ValueError, AttributeError):
                # raised rather than sys.exit: in the web app, SystemExit would stop the
                # server worker handling the request
                raise RegionError(
                    "Window (-w/--window) inproperly formatted, "
                    "an example of accepted formats is: 'chr5:150200605-150423790'"
                ) from None
        self.start = self.begin  # start as alias for begin
        self.size = self.end - self.begin
        if self.size < 0 or self.begin < 0:
            raise RegionError(
                "Window (-w/--window) inproperly formatted, "
                "begin of the interval has to be smaller than end"
            )
        self.string = f"{self.chromosome}_{self.begin}_{self.end}"
        self.fmt = f"{self.chromosome}:{self.begin}-{self.end}"

    def _resized(self, new_half_size):
        middlepoint = (self.begin + self.end) / 2
        return Region(
            tup=(
                self.chromosome,
                # zooming out near the start of a chromosome would go below 0
                max(0, int(middlepoint - new_half_size)),
                int(middlepoint + new_half_size),
            )
        )

    def __mul__(self, other):
        return self._resized(int((self.size * other) / 2))

    def __truediv__(self, other):
        return self._resized(int((self.size / other) / 2))
