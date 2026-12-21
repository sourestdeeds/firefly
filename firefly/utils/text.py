"""
Words and numbers for a sentence.
"""


def plural(n, word, many=None):
    '''"1 light curve", "3 light curves" (`many` for an irregular plural).'''
    return f'{n} {word if n == 1 else (many or word + "s")}'


def clock(seconds):
    '''73 -> "1:13", 4000 -> "1:06:40".'''
    seconds = int(max(seconds, 0))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f'{hours}:{minutes:02d}:{secs:02d}' if hours else f'{minutes}:{secs:02d}'


def ranges(numbers):
    '''[0, 1, 2, 5, 7, 8] -> "0-2, 5, 7-8": runs of consecutive numbers written as ranges.'''
    numbers = sorted(set(numbers))
    parts, start = [], None
    for i, n in enumerate(numbers):
        if start is None:
            start = previous = n
        elif n == previous + 1:
            previous = n
        else:
            parts.append((start, previous))
            start = previous = n
        if i == len(numbers) - 1:
            parts.append((start, previous))
    return ', '.join(str(a) if a == b else f'{a}-{b}' for a, b in parts)
