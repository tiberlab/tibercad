//Units: nm
size = 2.4;
p = newp; Point(p) = {0,0,0,0.1};
p = newp; Point(p) = {size, 0, 0, 0.1};

Physical Point("left") = {p-1};
Line(1) = {p-1,p};
Physical Line("bulk") = {1};


