GENRE: an evolutionary design system.
Files are copyright (C) Gregory S. Hornby 1999-2003,
except where otherwise noted (the multi-objective
code is copyright Edwin de Jong 2002).

GENRE is free software; you can redistribute
it and/or modify it under the terms of the GNU Lesser
General Public License as published by the Free
Software Foundation; either version 2.1 of the License,
or (at your option) any later version.

This library is distributed in the hope that it will
be useful, but WITHOUT ANY WARRANTY; without even the
implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.  See the GNU Lesser General Public
License for more details.

The text of the GNU Lesser General Public License is
included with this library in the file LICENSE.TXT.
If this file is not included with this library write
to the Free Software Foundation, Inc., 59 Temple Place,
Suite 330, Boston, MA  02111-1307  USA


-----------------------------------------------------------------------

Command line options for GENRE:

The command line options are parsed in main.cpp in the function main().

-g : graphics off.
-G : graphics on (default).

-l / -L filename : filename to write log file to.

-N # : number of generations to run for.

-O A B : sets option A to value B.
  -O 1 B : selects the fitness function.
  -O 2 B : selects the set of terminals.
           B = 9 - 1 twist, 1 revolute
           B = 13 - 2 twists, 2 revolutes
           B = 14 - 2 twists, 2 revolutes (different probabilities)
           B = 16 - 2 revolutes
           B = 17 - equal probabilities
  -O 3 B : selects the build type.
  -O 4 B : selects the model type
    -O 4 1 : brick structures.
    -O 4 2 : 2D robots/genobots.
    -O 4 3 : 3D robots/genobots - controllers are either oscillators or
                neural networks, depending on the language used.
                In addition, morphology can be turned off to evolve just
                networks.
    -O 4 4 : computer programs.
  -O 5 B : number of arguments for each production rule.
  -O 6 B : number of condition-successor pairs for each production rule.
  -O 7 B : number of production rules.


-P N : turns on print option N
-p N : turns off print option N (note, they're all off by default).
For example:
-P 40  - outputs dot file for the neural networks.
         Use, "dot -Tps dir.net.49.dot -o dir.net.49.ps" to turn it into a
         postscript file.

-r filename : re-evaluate individual "filename".  The best individual from every
    ten generations is saved as "genre_gen.ind".

-R filename N : re-evaluate the Nth individual from a saved population.

-s N : seed value for the random number generator.
       Default is taken from the clock.
-S filename : seed individual for an evolutionary run.

-t N : set the current trial number to N (useful if GENRE crashes before completing
       the originally specified number of trials).

-T N : number of evolutionary runs.  Default is one run.

-U N : selective pressure.  The default is individuals are ranked according
       to fitness, then fitness is adjusted according to rank.

-x N : Crossover rate, 0.0 <= N <= 1.0.  The other offspring are created
       through mutation.


--------------------------------------------------------------------------

Some examples:

1.  Evolving tables (the default model type) using fitness function #8:
genre -O 1 8

2. Evolving robots:
genre -O 1 2 -O 2 13 -O 3 1 -O 4 3 -O 5 2 -O 6 2 -O 7 10 -N 100
genre -O 1 2 -O 2 13 -O 3 1 -O 4 3 -O 5 2 -O 6 3 -O 7 15 -N 100

3.  This fitness function for robots is a function of distance only:
genre -g -O 1 4 -O 2 13 -O 3 1 -O 4 3 -O 5 2 -O 6 2 -O 7 15 -N 100

4.  Here, maximum "line-length" of robot-bodies is limited to three:
genre -g -O 1 4 -O 2 13 -O 3 1 -O 4 3 -O 5 2 -O 6 2 -O 7 15 -N 100

5.  The previous configurations for evolving robots used oscillators
for controllers.  This one uses neural networks:
genre -g -O 1 2 -O 2 41 -O 3 5 -O 4 3 -O 5 1 -O 6 2 -O 7 15 -N 100

6.  This prints some info that is useful for debugging:
genre -g -O 1 2 -O 2 22 -O 3 5 -O 4 3 -O 5 2 -O 6 3 -O 7 15 -s 1 -P 12

7.  A generative representation is the default representation.
This configures GENRE to use a non-generative representation:
genre -O 1 8 -O 5 -1 -O 7 1

8.  Here is a non-generative representation, function of distance,
with maximum-line-length = three:
genre -g -O 1 4 -O 2 13 -O 3 1 -O 4 3 -O 5 -1 -O 7 1 -N 100

9.  There's even a "blind-watchmaker" ability implemented, although
its not working as well as when originally implemented.  Here it is
configured for user-direct evolution of trees:
genre -O 3 10 -O 4 3 -O 7 5 -O 10 1 -O 8 2
De/Select parents with the left mouse button, and they will be highlighted
in blue.  Individuals that will be replaced are highlighted in red.
Click the right mouse button to create the next generation.

10.  Evolving networks:
genre -g -O 3 5 -O 4 3 -O 2 30 -O 1 10

11.  Evolving networks and morphologies for 3D robots:
genre -g -O 3 5 -O 4 3 -O 2 20

12.  Sensors & balls/light-sources:
genre -O 1 5 -O 3 5 -O 4 3 -O 2 25

----------------------------------------------------------

GUI Instructions:

<space> : increments time (for use with the robots).
q, w & the arrow keys : rotate the world.
1-9 on the numeric keypad : translate the world.
z : zoom in
x : zoom out
p : print screen to the file window.ppm
c : toggles on/off capturing sequences of images and saving them in
    numbered files (useful for creating gifs and mpegs).
<esc> : exits.

----------------------------------------------------------

For citing GENRE please use:

Hornby, Gregory S.  Generative Representations for Evolutionary
Design Automation. Brandeis University, Dept. of Computer Science,
Ph.D. Dissertation. 2003.
