#include <iostream>
#include <string>
#include <algorithm>
#include <math.h>
#include "helix.h"

string reverseString(string text)
{
    string result_string;
    for(int i = text.length()-1;i>=0;--i)
    {
        result_string += text[i];
    }
    return result_string;
}
int main()
{
    Helix h = Helix(1,2,3,4,"AAAAAA");
    printf("Hello World!");
    std::cout<<"Hello World!";
    return 0;
}