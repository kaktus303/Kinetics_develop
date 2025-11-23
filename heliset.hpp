#pragma once
#include <vector>
#include <string>
#include <memory>
#include <algorithm>
#include "helix.hpp"
#include "slid_helix.hpp"
const int FreeEnergy[37] =	/* Turner D.H. and Sugimoto N. (1988)	*/
{							/* RNA structure prediction				*/
							/* Ann.Rev.Biophys.Biophys.Chem. 17,	*/
							/* pp. 167-92; Table 1					*/
							/* SAME	order of pairs as is defined	*/
							/* in StaComp function					*/
9	/*AA*/,		21	/*AC*/,		7	/*AU*/,		5	/*AG*/,		9	/*AU*/,		17	/*AG*/,
	/*UU*/			/*UG*/			/*UG*/			/*UU*/			/*UA*/			/*UC*/

18	/*CA*/,		29	/*CC*/,		15	/*CU*/,		15	/*CG*/,		17	/*CU*/,		20	/*CG*/,
	/*GU*/			/*GG*/			/*GG*/			/*GU*/			/*GA*/			/*GC*/

7	/*UA*/,		13	/*UC*/,		5	/*UU*/,		6	/*UG*/,		5	/*UU*/,		15	/*UG*/,
	/*GU*/			/*GG*/			/*GG*/			/*GU*/			/*GA*/			/*GC*/

5	/*GA*/,		19	/*GC*/,		5	/*GU*/,		5	/*GG*/,		7	/*GU*/,		15	/*GG*/,
	/*UU*/			/*UG*/			/*UG*/			/*UU*/			/*UA*/			/*UC*/

11	/*UA*/,		23	/*UC*/,		5	/*UU*/,		7	/*UG*/,		9	/*UU*/,		18	/*UG*/,
	/*AU*/			/*AG*/			/*AG*/			/*AU*/			/*AA*/			/*AC*/

23	/*GA*/,		34	/*GC*/,		19	/*GU*/,		13	/*GG*/,		21	/*GU*/,		29	/*GG*/,
	/*CU*/			/*CG*/			/*CG*/			/*CU*/			/*CA*/			/*CC*/
0	/* No complementarity */
};
static const char ComCode[6][7] = { 
    "000110",  // A
    "001000",  // C  
    "010100",  // G
    "101000",  // U
    "100000",  // T
    "000000"   // N
};
class heliset
{
public:
    std::vector<std::vector<int>> Compatible;
    std::vector<std::vector<int>> bind_pairs;
    int heliset_size = 0;

    std::vector<std::shared_ptr<slid_helix>> slid_heliset_process;
    std::vector<std::shared_ptr<slid_helix>> slid_heliset_array;
    std::vector<std::shared_ptr<helix>> helices;

    heliset(const std::string s);

    void add_helix(int A, int B, int C, int D, const std::string &seq);
    std::string reverse(const std::string &s);
    int isCompatible(std::shared_ptr<helix> a, std::shared_ptr<helix> b);
    void sort();

    std::shared_ptr<helix> get(int index);
    size_t size() const;
    std::shared_ptr<helix> operator[](int index);

    void add_to_graph(double CurrTime, double LiveTime, const std::vector<int> &exist_helises);
    int contain(std::shared_ptr<helix> a);
};
