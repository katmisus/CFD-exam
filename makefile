XX      = g++
CXXFLAGS = -std=c++17
INCLUDES = -I include
 
TARGET = cfd
BUILD  = build
 
SRCS = $(shell find src -name "*.cpp")
OBJS = $(patsubst src/%.cpp, $(BUILD)/%.o, $(SRCS))
 
$(TARGET): $(OBJS)
	mkdir -p output
	$(CXX) $(CXXFLAGS) $(OBJS) -o $(TARGET)
 
$(BUILD)/%.o: src/%.cpp
	mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@
 
clean:
	rm -rf $(BUILD) $(TARGET)
 
clean_output:
	rm -f output/*.vtk
 
.PHONY: clean clean_output