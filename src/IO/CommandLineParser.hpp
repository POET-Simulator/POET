#ifndef POET_IO_COMMAND_LINE_PARSER_HPP_
#define POET_IO_COMMAND_LINE_PARSER_HPP_

#include <poet.hpp>

namespace poet {

/**
 * @brief Handles CLI parsing, parameter validation, and R initialization inputs.
 */
class CommandLineParser {
public:
  enum class ParseResult { OK = 0, ERROR = 1, HELP = 2 };

  /**
   * @brief Parse command line arguments and populate RuntimeParameters.
   *
   * @param argc Argument count
   * @param argv Argument vector
   * @param params Output runtime parameters struct
   * @param rank MPI process rank
   * @return ParseResult OK on success, ERROR or HELP otherwise
   */
  static ParseResult parse(int argc, char **argv, RuntimeParameters &params,
                           int rank = 0);
};

} // namespace poet

#endif // POET_IO_COMMAND_LINE_PARSER_HPP_
