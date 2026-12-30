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
| `MAXIMUM_SEQUENCES_PER_PAYLOAD` | 120 | Sequences in one request |
| `MAXIMUM_FIELDS_PER_QUERY` | 500 | Fields selected in one request |

## Tests

The tests need JDK 25, Gradle 9 and checkouts of sierra-core and asi_interpreter
next to this one. `SIERRA_CORE_DIR` and `ASI_INTERPRETER_DIR` set other paths.

```bash
gradle :check
```

This fails when the tests cover less than 90% of the lines. The report is in
`build/reports/jacoco/test/html`.

- The tests use the test viruses and the recorded postalign output of
  sierra-core, so they need neither hivfacts nor postalign.
- `src/test/resources/expected` has the schema and answers with all fields.
  After an intended change, run the tests once with `UPDATE_EXPECTED=1` and
  check the difference before the commit.
- `src/test/resources/graphqlQueries` has the queries of the known clients.
