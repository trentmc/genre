#######################################
# GENRE: An evolutionary design system.
# Copyright (C) 1999-2003, Gregory S. Hornby.
# hornby@email.arc.nasa.gov
# http://ic.arc.nasa.gov/people/hornby
# 
# This library is free software; you can redistribute
# it and/or modify it under the terms of the GNU Lesser
# General Public License as published by the Free
# Software Foundation; either version 2.1 of the License,
# or (at your option) any later version.
# 
# This library is distributed in the hope that it will
# be useful, but WITHOUT ANY WARRANTY; without even the
# implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE.  See the GNU Lesser General Public
# License for more details.
# 
# The text of the GNU Lesser General Public License is
# included with this library in the file LICENSE.TXT.
# If this file is not included with this library write
# to the Free Software Foundation, Inc., 59 Temple Place,
# Suite 330, Boston, MA  02111-1307  USA
#######################################


SHELL	= /bin/sh
PROGS = `ls *.c | sed 's/\.c$$//'`
PROG = genre

CC	= gcc
C++	= g++

# Pick your optimization level:
CFLAGS = -g -Wall
#CFLAGS = -O2
#CFLAGS = -O3 -DOPTIMIZE
#CFLAGS = -Wall -O3 -mcpu=i686 -march=i686 -fforce-addr -fomit-frame-pointer -finline-functions -funroll-loops -frerun-cse-after-loop -frerun-loop-opt -malign-functions=4 -fexpensive-optimizations -DOPTIMIZE


### --- For Linux ---
LDFLAGS = -lGL -lGLU
#CINCLUDE  = -I/usr/include/GL -I/usr/local/include/GL


make:		$(PROG)


genre:		deme_lsys.o graphic.o ind_lsys.o main_lsys.o \
		stats.o general.o pop_lsys.o algebra.o \
		prod_body.o lsystem.o network.o neuron.o \
		bars2d.o bars3d.o build_bricks.o programs.o cokus.o multi_obj.o
		$(C++) $(CFLAGS) $(CINCLUDE) -o genre \
		deme_lsys.o graphic.o ind_lsys.o main_lsys.o \
		stats.o general.o pop_lsys.o algebra.o \
		prod_body.o network.o neuron.o multi_obj.o \
		bars3d.o build_bricks.o bars2d.o programs.o cokus.o \
		lsystem.o $(AUXLIBS) $(LDFLAGS) -lm


#==============================================================================
# Target for the tester object module
#==============================================================================

general.o:		general.cpp general.h
			$(C++) $(CFLAGS) $(CINCLUDE) -c general.cpp

quat.o:			quat.cpp quat.h general.h
			$(C++) $(CFLAGS) -c quat.cpp

algebra.o:		algebra.cpp algebra.h
			$(C++) $(CFLAGS) -c algebra.cpp

lsystem.o:		lsystem.cpp lsystem.h general.h algebra.h \
			build_bricks.h bars2d.h bars3d.h programs.h
			$(C++) $(CFLAGS) -c lsystem.cpp

build_bricks.o:		build_bricks.cpp build_bricks.h lsystem.h general.h algebra.h
			$(C++) $(CFLAGS) -c build_bricks.cpp

bars2d.o:		bars2d.cpp bars2d.h lsystem.h general.h algebra.h
			$(C++) $(CFLAGS) -c bars2d.cpp

bars3d.o:		bars3d.cpp bars3d.h lsystem.h general.h algebra.h
			$(C++) $(CFLAGS) -c bars3d.cpp

programs.o:		programs.cpp programs.h lsystem.h general.h algebra.h
			$(C++) $(CFLAGS) -c programs.cpp

tree.o:		tree.cpp tree.h general.h
		$(C++) $(CFLAGS) -c tree.cpp

ind_tree.o:	ind_tree.cpp ind_tree.h tree.h general.h
		$(C++) $(CFLAGS) -c ind_tree.cpp

main.o:		main.cpp pop.h ind_net.h
		$(C++) $(CFLAGS) $(CINCLUDE) -c main.cpp

main_net.o:	main.cpp pop.h ind_net.h
		$(C++) $(CFLAGS) $(CINCLUDE) -DNETWORK -o main_net.o -c main.cpp

main_vec.o:	main.cpp pop.h ind_vec.h
		$(C++) $(CFLAGS) $(CINCLUDE) -DVECTOR -o main_vec.o -c main.cpp

main_cell.o:	main.cpp pop.h ind_cell.h
		$(C++) $(CFLAGS) $(CINCLUDE) -DCELLULAR -o main_cell.o -c main.cpp

main_lsys.o:	main.cpp pop.h ind_lsys.h
		$(C++) $(CFLAGS) $(CINCLUDE) -DLSYSTEM -o main_lsys.o -c main.cpp

pop.o:		pop.cpp pop.h general.h deme.h ind_net.h
		$(C++) $(CFLAGS) -c pop.cpp

pop_net.o:	pop.cpp pop.h general.h deme.h ind_net.h
		$(C++) $(CFLAGS) -DNETWORK -o pop_net.o -c pop.cpp

pop_vec.o:	pop.cpp pop.h general.h deme.h ind_vec.h
		$(C++) $(CFLAGS) -DVECTOR -o pop_vec.o -c pop.cpp

pop_cell.o:	pop.cpp pop.h general.h deme.h ind_cell.h
		$(C++) $(CFLAGS) -DCELLULAR -o pop_cell.o -c pop.cpp

pop_lsys.o:	pop.cpp pop.h general.h deme.h ind_lsys.h
		$(C++) $(CFLAGS) -DLSYSTEM -o pop_lsys.o -c pop.cpp

deme.o:		deme.cpp deme.h general.h ind_net.h stats.h prod_body.h
		$(C++) $(CFLAGS) -c deme.cpp

deme_net.o:	deme.cpp deme.h general.h ind_net.h
		$(C++) $(CFLAGS) -DNETWORK -o deme_net.o -c deme.cpp

deme_vec.o:	deme.cpp deme.h general.h ind_vec.h
		$(C++) $(CFLAGS) -DVECTOR -o deme_vec.o -c deme.cpp

deme_cell.o:	deme.cpp deme.h general.h ind_cell.h
		$(C++) $(CFLAGS) -DCELLULAR -o deme_cell.o -c deme.cpp

deme_lsys.o:	deme.cpp deme.h general.h ind_lsys.h prod_body.h
		$(C++) $(CFLAGS) -DLSYSTEM -o deme_lsys.o -c deme.cpp

graphic.o:	graphic.cpp graphic.h general.h
		$(C++) $(CFLAGS) $(CINCLUDE) -c graphic.cpp

individ.o:	individ.cpp individ.h general.h
		$(C++) $(CFLAGS) -c individ.cpp

ind_net.o:	ind_net.cpp ind_net.h general.h
		$(C++) $(CFLAGS) -c ind_net.cpp

ind_vec.o:	ind_vec.cpp ind_vec.h general.h
		$(C++) $(CFLAGS) -c ind_vec.cpp

ind_cell.o:	ind_cell.cpp ind_cell.h general.h
		$(C++) $(CFLAGS) -c ind_cell.cpp

ind_lsys.o:	ind_lsys.cpp ind_lsys.h prod_body.h general.h lsystem.h
		$(C++) $(CFLAGS) -c ind_lsys.cpp

prod_body.o:	prod_body.cpp prod_body.h ind_lsys.h general.h lsystem.h
		$(C++) $(CFLAGS) -c prod_body.cpp

stats.o:	stats.cpp stats.h general.h
		$(C++) $(CFLAGS) -c stats.cpp

cokus.o:	cokus.cpp
		$(C++) $(CFLAGS) -c cokus.cpp

neuron.o:	neuron.cpp neuron.h network.h
		$(C++) $(CFLAGS) -c neuron.cpp

network.o:	network.cpp network.h neuron.h
		$(C++) $(CFLAGS) -c network.cpp

multi_obj.o:	multi_obj.cpp multi_obj.h
		$(C++) $(CFLAGS) -c multi_obj.cpp

.PHONY:		clean

clean:		
		rm -f deme*.o graphic.o ind*.o main*.o neuron.o stats.o
		rm -f general.o pop*.o prod_body.o lsystem.o network.o
		rm -f build_bricks.o bars2d.o bars3d.o programs.o multi_obj.o
		rm -f algebra.o cokus.o
		rm -f core

clean_all:		
		rm -f *.o
		rm -f core
