# ----------------------------
# CircSim - simulateur de circuits pour TI-83 Premium CE
# ----------------------------

NAME = CIRCSIM
ICON = icon.png
DESCRIPTION = "CircSim - simulateur de circuits"
COMPRESSED = NO
ARCHIVED = NO

CFLAGS = -Wall -Wextra -Oz
CXXFLAGS = -Wall -Wextra -Oz

# ----------------------------

include $(shell cedev-config --makefile)
