PROG		= isotopes
LIBS            = -lm 
CFLAGS          = -g -Dlinux -Wall $(DBXFLAGS) $(INCLUDE)
LDFLAGS         = $(LIBDIR) $(LIBS)

$(PROG):	$(PROG).o;	cc -o $@ $(PROG).o $(LDFLAGS)
clean:		;		rm -f *.o *~ *.bak core
install:	;		strip $(PROG); mv -f $(PROG) $(HOME)/bin/chemie/$(PROG)

# $Id$
