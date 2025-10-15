#include "helix.h" 
    Helix::Helix(int left_shoulder_start_par, int left_shoulder_end_par, int right_shoulder_start_par, int right_shoulder_end_par, std::string sequence)
    {
        left_shoulder_start = left_shoulder_start_par;
        left_shoulder_end = left_shoulder_end_par;
        right_shoulder_start = right_shoulder_start_par;
        right_shoulder_end = right_shoulder_end_par;
        Left = sequence.substr(left_shoulder_start, left_shoulder_end - left_shoulder_start); // levoe plecho
        Right = reverseString(sequence.substr(right_shoulder_start,  right_shoulder_end- right_shoulder_start)); // perevernutoe pravoe
        // energy = energy_calculation(Left, Right);
        // k_break =  ( (Right.length()-1) * k0 * Math.exp(energy / (RT)));
        // graph = new double[rna1.graph_step];
        grown_time = 0;
    }
    string Helix::reverseString(string text)
    {
    string result_string;
    for(int i = text.length()-1;i>=0;--i)
    {
        result_string += text[i];
    }
    return result_string;
    }
