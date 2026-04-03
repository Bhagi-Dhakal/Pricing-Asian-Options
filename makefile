########################################################
# Author     : Bhagi Dhakal
########################################################

CXX := g++

CXXFLAGS := -O3 -Wall -std=c++26
LINK := $(CXX)

EXEC := main


$(EXEC) : $(EXEC).o
	$(LINK) $(LDFLAGS) $^ $(LDLIBS) -o $@


main.o : main.cc PricingMethod.hpp


.PHONY : clean
clean :
	@$(RM) $(EXEC) a.out core
	@$(RM) *.o *.d *~
	@echo "Cleanup complete."

