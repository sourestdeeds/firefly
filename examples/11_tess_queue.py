"""
Every TESS planet in a queue, each fitted with the default settings.

tess('nasa') is the list that comes with Firefly: 541 planets that had 120 s light curves in June 2021. Planets found
since are not in it: add them by name.

This is weeks of work: half of our own fits took more than 50 minutes, and one in ten more than three hours. So start
with a few, and give a larger number later, or none for all of them. The queue has a name, so it goes on in the same
folder and fits only what has no result yet. That also holds after Ctrl-C or a restart of the machine.

Downloads: the exoplanet archives, and the TESS light curves of each planet when its turn comes. Needs the network.
Output: ~/firefly-examples/11_tess_queue/firefly_runs/. Run time: not timed.

Run:  python examples/11_tess_queue.py 3        the first three
      python examples/11_tess_queue.py          all of them
"""
import sys

from _setup import start

if __name__ == '__main__':
    start('11_tess_queue')
    from firefly import Queue, tess
    from firefly.prior.archive import catalog

    planets, _, _ = tess('nasa')            # tess('nasa', survey='WASP') gives the WASP planets alone

    # A few planets have been renamed or removed since. firefly() takes the closest name, which can be another planet,
    # so keep only those that the archive has under exactly this name.
    catalog.load()
    planets = [planet for planet in planets if catalog.search(planet)[0][1] == 100]

    if len(sys.argv) > 1:
        planets = planets[:int(sys.argv[1])]

    q = Queue('tess')
    for planet in planets:
        q.add(planet)                       # the arguments of firefly() can follow: q.add(planet, nlive=2000)
    table = q.run()

    # A planet that fails does not stop the others. The table is also in firefly_runs/queue/tess/summary.csv, beside a log for
    # each planet, and the zip of each fit is in firefly_runs/folded/. A verdict is no proof: look at the plots too.
    print(table[table.state == 'done'][['planet', 'verdict', 'Rp/R*', 'a/R*', 'minutes']])
