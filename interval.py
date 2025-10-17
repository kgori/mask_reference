import bisect

class Interval():
    def __init__(self, lower, upper):
        self.lower = lower
        self.upper = upper

    def __contains__(self, item):
        return self.lower <= item <= self.upper

    def __repr__(self):
        return 'Interval({}, {})'.format(self.lower, self.upper)

    def __lt__(self, other):
        return (self.lower, self.upper) < (other.lower, other.upper)

    def __eq__(self, other):
        return (self.lower, self.upper) == (other.lower, other.upper)

    def __len__(self):
        return self.upper - self.lower + 1

    def intersects(self, other):
        return other.lower <= self.upper and other.upper >= self.lower

    def merge(self, other):
        if not self.intersects(other):
            raise ValueError('Intervals do not intersect')
        return Interval(min(self.lower, other.lower), max(self.upper, other.upper))

    def absorb(self, other):
        if self.intersects(other):
            self.lower = min(self.lower, other.lower)
            self.upper = max(self.upper, other.upper)
            return True
        return False

class IntervalList():
    def __init__(self):
        self.intervals = []

    def add(self, interval):
        i = bisect.bisect_left(self.intervals, interval)

        # Find range of overlapping intervals
        start = i
        while start > 0 and self.intervals[start - 1].intersects(interval):
            start -= 1

        end = i
        while end < len(self.intervals) and self.intervals[end].intersects(interval):
            end += 1

        # Merge overlapping intervals
        if start < end:
            for j in range(start, end):
                interval.absorb(self.intervals[j])
            # Replace overlapping intervals with merged interval
            self.intervals[start:end] = [interval]
        else:
            # No overlaps, just insert
            self.intervals.insert(i, interval)

    def as_list(self):
        return self.intervals

    def __repr__(self):
        return 'IntervalList({})'.format(self.intervals)

    def __iter__(self):
        return iter(self.intervals)
