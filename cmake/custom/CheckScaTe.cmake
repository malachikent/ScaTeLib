execute_process(
   COMMAND python ${CMAKE_SOURCE_DIR}/doc/update_doc.py
   OUTPUT_VARIABLE _output
   OUTPUT_STRIP_TRAILING_WHITESPACE
   )

if(NOT ${_output} MATCHES "TESTSTATUS: GOOD")
   message( "Source check not passed:" )
   message( ${_output} )
   message(FATAL_ERROR "Source check not passed" )
endif()
