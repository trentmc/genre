/***************************************************
GENRE: An evolutionary design system.
Copyright (C) 1999-2003, Gregory S. Hornby.
hornby@email.arc.nasa.gov
http://ic.arc.nasa.gov/people/hornby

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

#ifndef PROGRAMS_HEADER_FILE
#define PROGRAMS_HEADER_FILE

#include "general.h"

class Graphic;
class Individual;
class Pop;
class Deme;

typedef struct struct_prog_stack
{
  int execute_code;
} sProg_Stack;




int run_program(int data_len, int *data);
int fitness_program1(ModelStruct *model);
int fitness_program(ModelStruct *model);
int build_program(int length, LString *command, Real *args);


#endif
