# Sierra GraphQL

[![Test](https://github.com/hivdb/sierra-graphql/actions/workflows/test.yml/badge.svg)](https://github.com/hivdb/sierra-graphql/actions/workflows/test.yml)

The GraphQL API of [Sierra](https://github.com/hivdb/sierra). It defines the
schema and gets the answers from
[sierra-core](https://github.com/hivdb/sierra-core). The services for HIV, HBV,
HCV, EBV and SARS-CoV-2 share it; each service adds the data of its virus and
the web layer.

## Use

A service includes this repository, sierra-core and
[asi_interpreter](https://github.com/hivdb/asi_interpreter) as Git submodules
and lists them in its `settings.gradle`:

```groovy
include 'sierra-core', 'sierra-graphql', 'asi_interpreter'
```

```java
GraphQL graphQL = SierraSchema.makeGraphQL(virus);
```

Always use `makeGraphQL` for a public service. It applies the limits for large
and cyclic queries. `GraphQLErrorFormatter` and `UncaughtExceptionMapper` keep
Java details out of the error messages and log them under an error ID instead.

These environment variables change the limits:

| Variable | Default | Limit |
|---|---|---|
| `MAXIMUM_SEQUENCES_PER_PAYLOAD` | 120 | Sequences in one request, in all its `sequenceAnalysis` fields together |
| `MAXIMUM_FIELDS_PER_QUERY` | 500 | Fields selected in one request |
| `MAXIMUM_ANALYSES_PER_QUERY` | 5 | Analyses, such as `sequenceAnalysis`, in one request |
| `MAXIMUM_RESPONSE_BASE_SIZE` | 300000 | Characters in one response, see below |
| `MAXIMUM_RESPONSE_SIZE_PER_ANALYSIS` | 750000 | Added for each sequence, pattern etc. which was analyzed, up to `MAXIMUM_SEQUENCES_PER_PAYLOAD` |
| `MAXIMUM_RESPONSE_SIZE_PER_REQUEST_CHARACTER` | 50 | Added for each character of the query and variables |

The last three are added up to one limit for the size of the response. The base
size is for reference data. The request counts because the report of sequence
reads repeats all the reads.

## Change the schema

The schema is written in the GraphQL schema definition language, in
[`src/main/resources/edu/stanford/hivdb/graphql`](src/main/resources/edu/stanford/hivdb/graphql).
It is the same for all viruses, except:

- `SchemaDefinition` adds the enums with the genes, strains, drugs, drug classes,
  mutation types, subtypes and algorithms of the virus, and sets the default
  value of every argument named `includeGenes` or `algorithm`.
- `drug-resistance.graphqls` is left out for a virus without an algorithm.
- A virus adds its own types and fields with a `VirusGraphQLExtension`.

To add a field, add it to the `.graphqls` file. It gets its value from the Java
property of the same name. If there is no such property, or the field has
arguments, add a data fetcher to the `*Fetchers` class of its type.

## Tests

The tests need JDK 25, Gradle 9 and checkouts of sierra-core and asi_interpreter
next to this one. `SIERRA_CORE_DIR` and `ASI_INTERPRETER_DIR` set other paths.

```bash
gradle :check
```

This fails when the tests cover less than 90% of the lines (the report is in
`build/reports/jacoco/test/html`), or when a linter finds something:

- [Spotless](https://github.com/diffplug/spotless) checks the whitespace (the
  code is indented with tabs) and the imports. `gradle :spotlessApply` fixes
  them.
- [Checkstyle](https://checkstyle.org) checks for some mistakes and for
  missing Javadoc on public classes and methods; its rules are in
  [config/checkstyle/checkstyle.xml](config/checkstyle/checkstyle.xml).
- [Error Prone](https://errorprone.info) and `javac -Xlint:all` check for bugs
  when the code is compiled. Warnings fail the build. Error Prone only runs
  when this repository is built alone, not as a submodule of a service.
- `javadoc` checks that the Javadoc comments are valid.

- The tests use the test viruses and the recorded postalign output of
  sierra-core, so they need neither hivfacts nor postalign.
- `src/test/resources/expected` has the schema and answers with all fields.
  After an intended change, run the tests once with `UPDATE_EXPECTED=1` and
  check the difference before the commit.
- `ApiSnapshot` in `src/testFixtures` makes these files. A service can use it for
  its own virus: add `testImplementation testFixtures(project(':sierra-graphql'))`
  and `graphql-java`, and see `SchemaTest` for an example.
- `src/test/resources/graphqlQueries` has the queries of the known clients.
