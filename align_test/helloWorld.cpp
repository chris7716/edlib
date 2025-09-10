#include <stdio.h>
#include <string.h>
#include <string>
#include "edlib.h"

std::string to_cigar(const char* ops, int length);

int main() {
    // Set config to get the alignment path
    EdlibAlignConfig config = edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, NULL, 0);
    const char* a_seq = "CTCTAGTTTGCGATAGTGTAGATACCGTCCTTGGATAGAGCACTGGAGATGGCTGGCTTTAATCTGCTGGAGTACCATGGAACACCGGTGATCATTCTGGTCACTTGGTCTGGAGCAATACCGGTCAACATGGTGGTGAAGTCACCGTAGTTGAAAACGGCTTCAGCAACTTCGACTGGGTAGGTTTCAGTTGGGTGGGCGGCTTGGAACATGTAGTATTGGGCTAAGTGAGCTCTGATATCAGAGACGTAGACACCCAATTCCACCAAGTTGACTCTTTCGTCAGATTGAGCTAGAGTGGTGGTTGCAGAAGCAGTAGCAGCGATGGCAGCGACACCAGCGGCGATTGAAGTTAATTTGACCATTGTATTTGTTTTGTTTGTTAGTGCTGATATAAGCTTAACAGGAAAGGAAAGAATAAAGACATATTCTCAAA";
    const char* b_seq = "CTCTAGTTTGCGATAGTGTAGATACCGTCTACGGATAGAGCACTAGAGATAGCTGGCTTTAATCTGCTGGAGTACCATGGAACACCAGTGATAACTCTGGTAACTTGGTCGGCGGGAATACCAGTCAACATGGTGGTGAAATCACCGTAGTTGAAAACAGCTTCTGCAATTTCAACTGGATAAGTTTCAGTTGGGTGAGCAGCTTAGAAAGAGTAGTATTCAGCCAAATGAGCTCTGATATCGGAAACATAAACACCTAATTCAACCAAATTAACTCTTTCGTCAGATTGAGATAATGTAGTGGTTGCTGCGGCGGAGGCACCAGCAGCAATGGCGGCGACACCGGCAGCGATTGAAGTTAATTTGACCATTGTATTTGTTGTTTTTTGGGTTATTGCTTAGTGATGATATAGGCTTAACTGGAAGGAAAAGAACAGAGAAATGTCTCAAA";

    EdlibAlignResult result = edlibAlign(
        a_seq,
        strlen(a_seq),
        b_seq,
        strlen(b_seq),
        config);

    printf("edit_distance('a', 'b') = %d\n", result.editDistance);

    // Print alignment operations
    // printf("alignment operations: ");
    // for (int i = 0; i < result.alignmentLength; i++) {
    //     switch (result.alignment[i]) {
    //         case EDLIB_EDOP_MATCH:      printf("M"); break;
    //         case EDLIB_EDOP_INSERT:     printf("I"); break;
    //         case EDLIB_EDOP_DELETE:     printf("D"); break;
    //         case EDLIB_EDOP_MISMATCH:   printf("X"); break;
    //     }
    // }
    // printf("\n");
    std::string op_str;
    for (int i = 0; i < result.alignmentLength; i++) {
        switch (result.alignment[i]) {
            case EDLIB_EDOP_MATCH:      op_str += '='; break;
            case EDLIB_EDOP_INSERT:     op_str += 'I'; break;
            case EDLIB_EDOP_DELETE:     op_str += 'D'; break;
            case EDLIB_EDOP_MISMATCH:   op_str += 'X'; break;
        }
    }
    std::string cigar = to_cigar(op_str.c_str(), op_str.length());
    printf("CIGAR: %s\n", cigar.c_str());

    std::string expected_cigar_from_cigzip = "29=3X12=1X5=1X35=1X5=1X1=1X6=1X8=1D2=1X1=1I1X6=1X17=1X17=1X5=1X4=1X3=1X5=1X2=1X14=1X2=1X4=1X3=3X8=2X2=1X2=1X14=1X2=1X2=1X2=1X5=1X5=1X5=1X2=1X19=1X2=2X2=1X8=1X1=2X2=2I2=1I1X1=1X4=1I1=1I1=1I4=1X8=1X2=1X33=1I2=4I1=2I2=1I1=1I1=1I6=1X7=1X7=1X4=1D5=1I3=1X1=1X3=1X2=1X1=1D6="; // your original cigar
    std::string expected_cigar_from_fastga = "29=1I1=1X1D12=1X5=1X35=1X5=1X1=1X6=1X8=1I2=1X1=1X1D6=1X17=1X17=1X5=1X4=1X3=1X5=1X2=1X14=1X2=1X4=1X3=1I1=1X1D8=2X2=1X2=1X14=1X2=1X2=1X2=1X5=1X5=1X5=1X2=1X19=1X2=2X2=1X8=1X1=2X2=1X1=6D1X6=1X5=1X8=1X2=1X33=1D2=1X4=9D6=1X7=1X7=1X4=1I5=1D3=1X1=1X3=1X2=1X1=1I6=";
    if (cigar == expected_cigar_from_cigzip) {
        printf("CIGZIP CIGAR matches!\n");
    } else if (cigar == expected_cigar_from_fastga) {
        printf("FASTGA CIGAR matches!\n");
    } else {
        printf("CIGAR does not match.\n");
    }
    // The following is the CIGAR retrieved from edlib. So that the output is CIGAR does not match. :(
    // CIGAR: 29=1I1=1X1D12=1X5=1X35=1X5=1X1=1X6=1X8=1X1=1D1=1X1=1I6=1X17=1X17=1X5=1X4=1X3=1X5=1X2=1X14=1X2=1X4=1X3=1X1D1=1I8=2X2=1X2=1X14=1X2=1X2=1X2=1X5=1X5=1X5=1X2=1X19=1X2=2D1=1D6=1X1=1X3=1X1=1X2D2=1D2=2X6=1X5=1X8=1X2=1X33=1D2=1X4=2D3=1X4=2D1=2D2=1D3=1D2=1D6=1X4=1I5=1D3=1X1=1X3=1X2=1X1=1I6=

    edlibFreeAlignResult(result);
}

std::string to_cigar(const char* ops, int length) {
    std::string cigar;
    if (length == 0) return cigar;

    char prev = ops[0];
    int count = 1;
    for (int i = 1; i < length; ++i) {
        if (ops[i] == prev) {
            ++count;
        } else {
            cigar += std::to_string(count) + prev;
            prev = ops[i];
            count = 1;
        }
    }
    cigar += std::to_string(count) + prev;
    return cigar;
}
