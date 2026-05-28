/***************************************************
GENRE: An evolutionary design system.
Copyright (C) 1999-2003, Gregory S. Hornby.
hornby@email.arc.nasa.gov
http://ic.arc.nasa.gov/people/hornby
This file contains code for evolution with a multi-objective
fitness function and was written by Edwin de Jong
(dejong@cs.uu.nl) and is copyright (C) Edwin de Jong 2002.

This library is free software; you can redistribute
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
****************************************************/
#ifndef MULTI_OBJ_HEADER_FILE
#define MULTI_OBJ_HEADER_FILE

int sort_multi_objective(int pop_size, int num_dims, int **fitnesses,
			 float *exp_childs, int max_pop_size);

#endif
