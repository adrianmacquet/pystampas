%module burstegard
%{
  #include "burstegard.h"
%}

%include "burstegard.h"
%include <std_vector.i>


%template(IntVector) std::vector<int>;


